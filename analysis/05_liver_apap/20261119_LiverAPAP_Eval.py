"""20261119_LiverAPAP_Eval.py

Liver injury Visium time course: evaluation fixed 19 Nov BEFORE any run (Dropbox Documentation/20261119_LiverAPAP_Plan.md;
Notion "Optional new results" §8). Descriptive; nothing feeds back into any test.
Reads a local copy of results/20261119_v0.2.5.2fast_LiverAPAP/ (*_node_table.csv, *_spots.csv).
Run:  python3 -I 20261119_LiverAPAP_Eval.py <result dir>   ->  <result dir>/eval/{eval_runs.csv, eval_nodes.csv, reading.txt}

1. Injury recovery per section and K0: the retained domain with the highest Dice overlap with the authors' injured spots
   (Fibrogenic_spot); precision, recall, Dice; recovered if Dice >= 0.5; that domain's share of spots.
2. Every tested split: Cramer's V between split side and injury label (spots in the node); median for retained vs merged.
3. Every tested split: AUC of log UMI per spot for the deeper side; depth-driven if >= 0.75 (reported, not a filter).
4. Retained domain count per section; agreement of the two mice per time point; recovered-domain share by time point.
Readings (judged at K0 4 and 8; K0 12 reported):
  Works            recovered in >= 5 of 6 sections at both K0 4 and 8, and median injury V of retained splits >
                   that of merged splits
  Does not work    recovered in <= 2 sections at both K0 4 and 8
  Partial          anything else (3-4 sections, only at 24 h, or >= 5 sections without the V condition)
Child sides: leaves 1..K0 of the node table are the k-means candidates 1..K0 (checked: n_v = spots in the leaf set).
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

D = sys.argv[1]
OUT = os.path.join(D, "eval"); os.makedirs(OUT, exist_ok=True)
SECTIONS = ["24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2"]; K0S = [4, 8, 12]


def cramer_v(a, b):
    t = pd.crosstab(np.asarray(a), np.asarray(b)).to_numpy().astype(float)
    if t.shape[0] < 2 or t.shape[1] < 2:
        return np.nan
    n = t.sum(); e = np.outer(t.sum(1), t.sum(0)) / n
    return np.sqrt(((t - e) ** 2 / e).sum() / (n * (min(t.shape) - 1)))


runs, nodes = [], []
for sec in SECTIONS:
    for K0 in K0S:
        tag = f"{sec}_K{K0}"
        sp = pd.read_csv(os.path.join(D, f"{tag}_spots.csv"))
        nt = pd.read_csv(os.path.join(D, f"{tag}_node_table.csv"))
        inj = sp.injured.to_numpy().astype(bool)
        best = dict(dice=0.0, precision=np.nan, recall=np.nan, share=np.nan, domain=np.nan)
        for k in np.unique(sp.domain):
            d = (sp.domain == k).to_numpy()
            tp = (d & inj).sum(); dice = 2 * tp / (d.sum() + inj.sum())
            if dice > best["dice"]:
                best = dict(dice=dice, precision=tp / d.sum(), recall=tp / inj.sum(), share=d.mean(), domain=int(k))
        runs.append(dict(section=sec, time_h=int(sec[:2]), mouse=sec[4:], K0=K0, retained_domains=int(sp.domain.nunique()),
                         root_p=float(nt.loc[nt.parent_id.isna(), "raw_p"].iloc[0]), injured_share=inj.mean(),
                         best_dice=best["dice"], best_precision=best["precision"], best_recall=best["recall"],
                         best_domain_share=best["share"], recovered=bool(best["dice"] >= 0.5)))
        leaves = {k: {k} for k in range(1, K0 + 1)}
        for _, r in nt.sort_values("node_id").iterrows():
            leaves[int(r.node_id)] = leaves[int(r.left_child_id)] | leaves[int(r.right_child_id)]
            assert sp.candidate.isin(leaves[int(r.node_id)]).sum() == r.n_v, (tag, r.node_id)
        for _, r in nt[nt.tested == True].iterrows():
            L, R = leaves[int(r.left_child_id)], leaves[int(r.right_child_id)]
            s = sp[sp.candidate.isin(L | R)]
            sL = s.candidate.isin(L).to_numpy(); lu = np.log(s.umi_total.to_numpy())
            deep = sL if np.median(lu[sL]) >= np.median(lu[~sL]) else ~sL
            auc = mannwhitneyu(lu[deep], lu[~deep]).statistic / (deep.sum() * (~deep).sum())
            nodes.append(dict(section=sec, K0=K0, node=int(r.node_id), root=bool(pd.isna(r.parent_id)), n=int(r.n_v),
                              n_small=int(min(sL.sum(), (~sL).sum())), p=r.raw_p, B=int(r.b_valid),
                              split="retained" if r.significant else "merged",
                              V_injury=cramer_v(sL, s.injured.to_numpy()), AUC_depth=auc, depth_driven=bool(auc >= 0.75)))

rn = pd.DataFrame(runs); nd = pd.DataFrame(nodes)
rn.to_csv(os.path.join(OUT, "eval_runs.csv"), index=False); nd.to_csv(os.path.join(OUT, "eval_nodes.csv"), index=False)
n4 = int(rn[(rn.K0 == 4)].recovered.sum()); n8 = int(rn[(rn.K0 == 8)].recovered.sum()); n12 = int(rn[(rn.K0 == 12)].recovered.sum())
vr = nd[nd.split == "retained"].V_injury.median(); vm = nd[nd.split == "merged"].V_injury.median()
if n4 >= 5 and n8 >= 5 and (np.isfinite(vr) and (not np.isfinite(vm) or vr > vm)):
    reading = "Works"
elif n4 <= 2 and n8 <= 2:
    reading = "Does not work"
else:
    reading = "Partial"
lines = [f"injury domain recovered (Dice >= 0.5): K0 4 {n4}/6, K0 8 {n8}/6, K0 12 {n12}/6",
         f"median injury V: retained {vr:.3f} (n={int((nd.split == 'retained').sum())}), merged {vm:.3f} (n={int((nd.split == 'merged').sum())})",
         f"depth-driven tested splits: {int(nd.depth_driven.sum())}/{len(nd)}",
         "READING " + reading]
open(os.path.join(OUT, "reading.txt"), "w").write("\n".join(lines) + "\n")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(rn.round(3).to_string(index=False)); print(nd.round(3).to_string(index=False)); print("\n".join(lines))
