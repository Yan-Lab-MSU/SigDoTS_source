"""20261120_LiverAPAP_MarkerGenes_extract.py

Marker-gene counts per spot for the liver figures (user, 20 Nov: "build the marker gene panel").
Gene list FIXED here before any domain-level expression was computed or looked at:
  pericentral   Glul, Cyp2e1, Oat            classic central-vein hepatocyte markers
  periportal    Cyp2f2, Hal, Sds             classic portal hepatocyte markers
  stress        Hmox1, Mt2, Atf3, Hspa1a     cell-stress / damage response
  immune        Cd68, Lyz2, Ccl2             macrophages and monocyte recruitment
  repair        Col1a1, Col3a1, Timp1        matrix deposition (collagen genes were excluded from the SigDoTS input)
Output: one wide CSV, one row per spot used in the SigDoTS runs (all 6 injured + 9 healthy sections): section, spot_id,
umi_total (all genes of that spot in the raw matrix), and the raw count of each marker gene.
Usage: python3 -I 20261120_LiverAPAP_MarkerGenes_extract.py <injured raw dir> <healthy raw dir> <injured result dir>
       <healthy result dir> <output csv>
"""
import sys, os, glob, gzip
import numpy as np, pandas as pd, h5py, scipy.sparse as sp, scipy.io as sio

RAW_I, RAW_H, RES_I, RES_H, OUT = sys.argv[1:6]
GENES = ["Glul", "Cyp2e1", "Oat", "Cyp2f2", "Hal", "Sds", "Hmox1", "Mt2", "Atf3", "Hspa1a", "Cd68", "Lyz2", "Ccl2",
         "Col1a1", "Col3a1", "Timp1"]
INJ = ["24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2"]
HEA = {"GSE192741_JBO001": ("GSE192741", "JBO001"), "GSE192741_JBO002": ("GSE192741", "JBO002"),
       "GSE192741_JBO003": ("GSE192741", "JBO003"), "GSE192741_JBO004": ("GSE192741", "JBO004"),
       "GSE192741_JBO006": ("GSE192741", "JBO006"), "GSE236424_Sample16A": ("GSE236424", "Sample16A"),
       "GSE236424_Sample16B": ("GSE236424", "Sample16B"), "GSE236424_Sample17": ("GSE236424", "Sample17"),
       "GSE236424_Sample18": ("GSE236424", "Sample18")}


def read_h5(f):
    with h5py.File(f, "r") as h:
        g = h["matrix"]; M = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:])
        genes = [x.decode() for x in g["features/name"][:]]; bcs = [x.decode() for x in g["barcodes"][:]]
    return M, genes, bcs


def take(M, genes, bcs, want_bc):
    j = pd.Index(bcs).get_indexer(want_bc); assert (j >= 0).all(), "spot barcode missing from the raw matrix"
    X = M[:, j].tocsr()
    umi = np.asarray(X.sum(0)).ravel()
    out = {}
    gi = pd.Index(genes)
    for g in GENES:
        k = np.where(gi == g)[0]; assert len(k) >= 1, f"{g} not in matrix"
        out[g] = np.asarray(X[k[0], :].todense()).ravel()
    return umi, out


rows = []
for s in INJ:
    spots = pd.read_csv(os.path.join(RES_I, f"{s}_K8_spots.csv"))
    M, genes, bcs = read_h5(os.path.join(RAW_I, f"Visium_{s}_raw_feature_bc_matrix.h5"))
    bc = spots.spot_id.str.replace(f"^t_{s}_", "", regex=True).str.replace("_1$", "-1", regex=True)
    umi, g = take(M, genes, bcs, bc.values)
    rows.append(pd.DataFrame(dict(section=s, spot_id=spots.spot_id, umi_total=umi, **g)))
for s, (gse, tag) in HEA.items():
    spots = pd.read_csv(os.path.join(RES_H, f"{s}_K8_spots.csv"))
    d = os.path.join(RAW_H, gse)
    if gse == "GSE236424":
        pre = [f for f in os.listdir(d) if f.endswith(f"_{tag}_matrix.mtx.gz")][0][:-len("matrix.mtx.gz")]
        M = sp.csc_matrix(sio.mmread(gzip.open(os.path.join(d, pre + "matrix.mtx.gz"))))
        genes = pd.read_csv(os.path.join(d, pre + "features.tsv.gz"), sep="\t", header=None)[1].tolist()
        bcs = pd.read_csv(os.path.join(d, pre + "barcodes.tsv.gz"), sep="\t", header=None)[0].tolist()
    else:
        M, genes, bcs = read_h5(glob.glob(os.path.join(d, f"*_{tag}.h5"))[0])
    bc = spots.spot_id.str.replace(f"^{s}_", "", regex=True)
    umi, g = take(M, genes, bcs, bc.values)
    rows.append(pd.DataFrame(dict(section=s, spot_id=spots.spot_id, umi_total=umi, **g)))
out = pd.concat(rows, ignore_index=True); out.to_csv(OUT, index=False)
chk = out.groupby("section").size()
print(chk.to_string()); print("written", OUT, out.shape)
