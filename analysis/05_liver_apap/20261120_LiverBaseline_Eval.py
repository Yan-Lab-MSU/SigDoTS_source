"""20261120_LiverBaseline_Eval.py

Healthy liver Visium baseline: evaluation fixed 20 Nov BEFORE any run (Notion §8). Descriptive; nothing feeds back.
Reads a local copy of results/20261120_v0.2.5.2fast_LiverBaseline/ (*_node_table.csv, *_spots.csv with eta).
Run:  python3 -I 20261120_LiverBaseline_Eval.py <result dir>   ->  <result dir>/eval/

Per section and K0 (8, 12): retained domain count; each domain's median zonation score eta and its category by the
section's eta tertiles (Pericentral / Mid-lobule / Periportal; "One domain" if no split).
Per tested split: V_zonation = Cramer's V(side, eta decile); AUC of log UMI for the deeper side (depth-driven if >= 0.75).
Readings (fixed):
  One domain                     no retained split in any section
  Zonation only                  every retained split that is not depth-driven has V_zonation >= 0.5
  Zonation plus other structure  at least one retained, not depth-driven split has V_zonation < 0.3
  Mixed                          otherwise
Child sides: leaves 1..K0 are the k-means candidates (checked: n_v = spots in the leaf set).
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

D = sys.argv[1]; OUT = os.path.join(D, "eval"); os.makedirs(OUT, exist_ok=True)
secs = sorted({f.split("_K")[0] for f in os.listdir(D) if f.endswith("_spots.csv") and "smoke" not in f})


def cramer_v(a, b):
    t = pd.crosstab(np.asarray(a), np.asarray(b)).to_numpy().astype(float)
    if t.shape[0] < 2 or t.shape[1] < 2:
        return np.nan
    n = t.sum(); e = np.outer(t.sum(1), t.sum(0)) / n
    return np.sqrt(((t - e) ** 2 / e).sum() / (n * (min(t.shape) - 1)))


runs, nodes, doms = [], [], []
for s in secs:
    for K0 in [8, 12]:
        tag = f"{s}_K{K0}"
        sp = pd.read_csv(os.path.join(D, f"{tag}_spots.csv")); nt = pd.read_csv(os.path.join(D, f"{tag}_node_table.csv"))
        q1, q2 = np.nanquantile(sp.eta, [1 / 3, 2 / 3]); K = sp.domain.nunique()
        for k in sorted(sp.domain.unique()):
            m = sp.domain == k; e = np.nanmedian(sp.eta[m])
            cat = "One domain" if K == 1 else ("Pericentral" if e <= q1 else ("Periportal" if e >= q2 else "Mid-lobule"))
            doms.append(dict(section=s, K0=K0, domain=int(k), n=int(m.sum()), eta_median=e, category=cat))
        runs.append(dict(section=s, K0=K0, spots=len(sp), retained_domains=int(K),
                         root_p=float(nt.loc[nt.parent_id.isna(), "raw_p"].iloc[0])))
        leaves = {k: {k} for k in range(1, K0 + 1)}
        for _, r in nt.sort_values("node_id").iterrows():
            leaves[int(r.node_id)] = leaves[int(r.left_child_id)] | leaves[int(r.right_child_id)]
            assert sp.candidate.isin(leaves[int(r.node_id)]).sum() == r.n_v, (tag, r.node_id)
        for _, r in nt[nt.tested == True].iterrows():
            L, R = leaves[int(r.left_child_id)], leaves[int(r.right_child_id)]
            q = sp[sp.candidate.isin(L | R)]
            side = q.candidate.isin(L).to_numpy(); lu = np.log(q.umi_total.to_numpy())
            deep = side if np.median(lu[side]) >= np.median(lu[~side]) else ~side
            auc = mannwhitneyu(lu[deep], lu[~deep]).statistic / (deep.sum() * (~deep).sum())
            ok = q.eta.notna().to_numpy()
            dec = pd.qcut(q.eta[ok].rank(method="first"), 10, labels=False).to_numpy()
            nodes.append(dict(section=s, K0=K0, node=int(r.node_id), root=bool(pd.isna(r.parent_id)), n=int(r.n_v),
                              p=r.raw_p, split="retained" if r.significant else "merged",
                              V_zonation=cramer_v(side[ok], dec), AUC_depth=auc, depth_driven=bool(auc >= 0.75)))

rn, nd, dm = pd.DataFrame(runs), pd.DataFrame(nodes), pd.DataFrame(doms)
rn.to_csv(os.path.join(OUT, "baseline_runs.csv"), index=False); nd.to_csv(os.path.join(OUT, "baseline_nodes.csv"), index=False)
dm.to_csv(os.path.join(OUT, "baseline_domains.csv"), index=False)
ret = nd[(nd.split == "retained") & ~nd.depth_driven]
if (nd.split == "retained").sum() == 0:
    reading = "One domain"
elif len(ret) and (ret.V_zonation >= 0.5).all():
    reading = "Zonation only"
elif (ret.V_zonation < 0.3).any():
    reading = "Zonation plus other structure"
else:
    reading = "Mixed"
lines = [f"sections {len(secs)}; retained splits {int((nd.split == 'retained').sum())} (depth-driven {int(((nd.split == 'retained') & nd.depth_driven).sum())})",
         "retained domains by K0: " + "; ".join(f"K0 {k}: " + ", ".join(map(str, g.retained_domains.tolist())) for k, g in rn.groupby("K0")),
         f"median V_zonation: retained {nd[nd.split == 'retained'].V_zonation.median():.3f}, merged {nd[nd.split == 'merged'].V_zonation.median():.3f}",
         "READING " + reading]
open(os.path.join(OUT, "reading.txt"), "w").write("\n".join(lines) + "\n")
pd.set_option("display.width", 250)
print(rn.round(3).to_string(index=False)); print(nd.round(3).to_string(index=False)); print(dm.round(3).to_string(index=False)); print("\n".join(lines))
