"""20261120_LiverAPAP_ZonationCheck.py

Liver injury Visium: follow-up after the main results (Guanao, 20 Nov: "run the zonation check"). Design fixed here
before computing. Does each tested SigDoTS split follow the injury, the lobule zonation, or both?
K0 8 and 12 only (Guanao, 20 Nov: K0 4 dropped as too coarse for over-segmentation; decided after the main results).

Zonation score per spot (eta, Halpern 2017 / Ben-Moshe 2022 two-step normalisation) from the paper's landmark genes
(Table S3A: 33 pericentral, 58 periportal hepatocyte genes): counts / spot UMI total, then each gene / its maximum over
the section's spots; PC = sum over pericentral genes, PP = sum over periportal genes; eta = PP / (PP + PC)
(0 pericentral, 1 periportal). Spots with PP + PC = 0 are left out of zonation measures.
Per tested split (spots in the node), retained vs merged:
  V_injury          Cramer's V(side, injured)
  V_zonation        Cramer's V(side, eta decile)
  injury_beyond     V(side, injured) within eta deciles (weighted by spots) minus its mean over 1,000 within-decile
                    permutations of the injury label
  zonation_beyond   V(side, eta decile) within injury strata (injured / not), weighted, minus its mean over 1,000
                    within-stratum permutations of eta decile
Per section: for the retained domain with the highest injury Dice, also its Dice with the size-matched pericentral set
(the same number of spots with the lowest eta).
Readings (fixed here): "injury beyond zonation" if the median injury_beyond of retained splits exceeds that of merged
splits; "zonation beyond injury" if the median zonation_beyond of retained splits exceeds that of merged splits; both,
one or neither are reported as such.
Usage: python3 -I 20261120_LiverAPAP_ZonationCheck.py <raw dir> <result dir>  ->  <result dir>/zonation/
"""
import sys, os
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

RAW, D = sys.argv[1], sys.argv[2]
OUT = os.path.join(D, "zonation"); os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261120); N_PERM = 1000
SECTIONS = ["24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2"]; K0S = [8, 12]
PC_GENES = """Abcb4 Abcb6 Abcc2 Adh1 Akr1c20 Aqp9 Avpr1a C130074G19Rik Ces2e Cyp2a5 Cyp2d40 Cyp2e1 Entpd5 Fam25c Gstm3
Gstm6 Gulo Hnf4a Igfbp1 Lect2 Lrg1 Pcsk6 Pdzk1 Pfkfb1 Slc19a2 Slc22a1 Slc22a18 Slc25a10 Spp2 Ugdh Ugt2b34 Ugt2b35
Vnn3""".split()
PP_GENES = """Abcb11 Agxt Aldh1b1 Aldh1l1 Aldh8a1 Aldob Amdhd1 Aox3 Arg1 Aspg Ass1 Bhmt C8a C8g C9 Car14 Cbs Ces3b Cps1
Cth Cyp2f2 Cyp2j5 Fbp1 Ftcd G6pc Gjb2 Gldc Gls2 Gm4952 Gnmt Gpt Gys2 Hal Hsd17b13 Hsd17b6 Igfals Igfbp2 Maob Mat1a
Mug2 Pbld2 Pck1 Pecr Pxmp2 Sds Serpina1c Slc17a2 Slc22a7 Slc27a5 Slc30a10 Slc38a4 Slco2b1 Srd5a1 Tat Tdo2 Tmem86b
Uox Uroc1""".split()
assert len(PC_GENES) == 33 and len(PP_GENES) == 58


def cramer_v(a, b):
    t = pd.crosstab(np.asarray(a), np.asarray(b)).to_numpy().astype(float)
    if t.shape[0] < 2 or t.shape[1] < 2:
        return np.nan
    n = t.sum(); e = np.outer(t.sum(1), t.sum(0)) / n
    return np.sqrt(((t - e) ** 2 / e).sum() / (n * (min(t.shape) - 1)))


def within_v(x, y, strata):
    vs, ws = [], []
    for q in np.unique(strata):
        m = strata == q
        v = cramer_v(x[m], y[m])
        if np.isfinite(v):
            vs.append(v); ws.append(m.sum())
    return np.average(vs, weights=ws) if ws else np.nan


def perm_excess(x, y, strata):
    obs = within_v(x, y, strata); perm = np.empty(N_PERM)
    idx = [np.where(strata == q)[0] for q in np.unique(strata)]
    for b in range(N_PERM):
        yp = y.copy()
        for m in idx:
            yp[m] = rng.permutation(yp[m])
        perm[b] = within_v(x, yp, strata)
    return obs - perm.mean()


meta = pd.read_csv(os.path.join(RAW, "Visium_Meta_data.txt"))
eta_rows, node_rows, dom_rows, gene_use = [], [], [], {}
for s in SECTIONS:
    with h5py.File(os.path.join(RAW, f"Visium_{s}_raw_feature_bc_matrix.h5"), "r") as h:
        g = h["matrix"]; M = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:])
        genes = np.array([x.decode() for x in g["features/name"][:]]); bcs = [x.decode() for x in g["barcodes"][:]]
    m = meta[meta.Mouse == f"t_{s}"].reset_index(drop=True)
    pos = pd.Series(np.arange(len(bcs)), index=bcs)
    j = pos.reindex(m.Spot_barcode.str.replace(f"t_{s}_", "", regex=False).str.replace(r"_1$", "-1", regex=True)).to_numpy()
    C = M[:, j].T.tocsr(); tot = np.asarray(C.sum(1)).ravel()
    def score(gl):
        gi = [np.where(genes == x)[0][0] for x in gl if (genes == x).any()]
        F = C[:, gi].toarray() / tot[:, None]; mx = F.max(0); F = F[:, mx > 0] / mx[mx > 0]
        return F.sum(1), len(gi), int((mx > 0).sum())
    pc, n_pc, n_pc_det = score(PC_GENES); pp, n_pp, n_pp_det = score(PP_GENES)
    eta = np.where(pc + pp > 0, pp / np.maximum(pc + pp, 1e-12), np.nan)
    gene_use[s] = dict(pc_found=n_pc, pc_detected=n_pc_det, pp_found=n_pp, pp_detected=n_pp_det)
    e = pd.DataFrame(dict(spot_id=m.Spot_barcode, eta=eta, injured=m.Fibrogenic_spot))
    eta_rows.append(e.assign(section=s))
    for K0 in K0S:
        spots = pd.read_csv(os.path.join(D, f"{s}_K{K0}_spots.csv"))
        assert (spots.spot_id.values == e.spot_id.values).all()
        spots["eta"] = eta
        nt = pd.read_csv(os.path.join(D, f"{s}_K{K0}_node_table.csv"))
        leaves = {k: {k} for k in range(1, K0 + 1)}
        for _, r in nt.sort_values("node_id").iterrows():
            leaves[int(r.node_id)] = leaves[int(r.left_child_id)] | leaves[int(r.right_child_id)]
        for _, r in nt[nt.tested == True].iterrows():
            L, R = leaves[int(r.left_child_id)], leaves[int(r.right_child_id)]
            q = spots[spots.candidate.isin(L | R) & spots.eta.notna()]
            side = q.candidate.isin(L).to_numpy().astype(int); inj = q.injured.to_numpy().astype(int)
            dec = pd.qcut(q.eta.rank(method="first"), 10, labels=False).to_numpy()
            node_rows.append(dict(section=s, K0=K0, node=int(r.node_id), root=bool(pd.isna(r.parent_id)), n=len(q),
                                  split="retained" if r.significant else "merged",
                                  V_injury=cramer_v(side, inj), V_zonation=cramer_v(side, dec),
                                  injury_beyond=perm_excess(side, inj, dec),
                                  zonation_beyond=perm_excess(side, dec, inj)))
        injb = spots.injured.to_numpy().astype(bool); best = None
        for k in np.unique(spots.domain):
            d = (spots.domain == k).to_numpy(); dice = 2 * (d & injb).sum() / (d.sum() + injb.sum())
            if best is None or dice > best[1]:
                best = (k, dice, d)
        k, dice_inj, d = best
        order = np.argsort(np.nan_to_num(spots.eta.to_numpy(), nan=np.inf)); pcset = np.zeros(len(d), bool); pcset[order[:d.sum()]] = True
        dice_zon = 2 * (d & pcset).sum() / (2 * d.sum())
        dom_rows.append(dict(section=s, K0=K0, domains=int(spots.domain.nunique()), best_domain=int(k), share=d.mean(),
                             dice_injury=dice_inj, dice_pericentral_size_matched=dice_zon,
                             eta_median_in=np.nanmedian(spots.eta[d]), eta_median_out=np.nanmedian(spots.eta[~d]) if (~d).any() else np.nan))

nodes = pd.DataFrame(node_rows); doms = pd.DataFrame(dom_rows); etas = pd.concat(eta_rows)
nodes.to_csv(os.path.join(OUT, "zonation_nodes.csv"), index=False); doms.to_csv(os.path.join(OUT, "zonation_domains.csv"), index=False)
etas.to_csv(os.path.join(OUT, "eta_per_spot.csv"), index=False)
med = nodes.groupby("split")[["V_injury", "V_zonation", "injury_beyond", "zonation_beyond"]].median()
ib = med.loc["retained", "injury_beyond"] > med.loc["merged", "injury_beyond"]
zb = med.loc["retained", "zonation_beyond"] > med.loc["merged", "zonation_beyond"]
reading = {(True, True): "both injury beyond zonation and zonation beyond injury", (True, False): "injury beyond zonation",
           (False, True): "zonation beyond injury", (False, False): "neither"}[(bool(ib), bool(zb))]
eta_check = etas.groupby(["section", "injured"]).eta.median().unstack()
lines = ["landmark genes found/detected: " + "; ".join(f"{k} PC {v['pc_detected']}/{v['pc_found']} PP {v['pp_detected']}/{v['pp_found']}" for k, v in gene_use.items()),
         "median eta (injured=1 vs 0): " + "; ".join(f"{i} {r[1]:.2f} vs {r[0]:.2f}" for i, r in eta_check.iterrows()),
         "medians by split:\n" + med.round(3).to_string(),
         f"n splits: retained {int((nodes.split == 'retained').sum())}, merged {int((nodes.split == 'merged').sum())}",
         "READING " + reading]
open(os.path.join(OUT, "reading.txt"), "w").write("\n".join(lines) + "\n")
pd.set_option("display.width", 250)
print(doms.round(3).to_string(index=False)); print(nodes.round(3).to_string(index=False)); print("\n".join(lines))
