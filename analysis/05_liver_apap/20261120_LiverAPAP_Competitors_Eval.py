"""20261120_LiverAPAP_Competitors_Eval.py

Liver injury Visium: SigDoTS vs HC-Wald, scSHC (same k-means candidates, K0 8 and 12) and CHOIR (own clustering, once per
section). Evaluation fixed 20 Nov before any competitor run. Descriptive.
Per method, section (and K0): number of clusters K; best single-cluster Dice with the authors' injured spots and
whether it is >= 0.5 ("recovered"); ARI with SigDoTS (same section; for CHOIR against SigDoTS at K0 8 and 12).
Summary per method: median K, sections with recovery, sections where the method returns as many clusters as candidates
(no merging; HC-Wald/scSHC only).
Reading (fixed): SigDoTS is "more parsimonious with equal or better recovery" against a competitor if its median K is
lower at both K0 and it recovers the injury in at least as many sections at both K0 (CHOIR compared with each K0).
Usage: python3 -I 20261120_LiverAPAP_Competitors_Eval.py <result dir with competitors/>  ->  <dir>/competitors/eval/
"""
import sys, os
import numpy as np, pandas as pd

D = sys.argv[1]; C = os.path.join(D, "competitors"); OUT = os.path.join(C, "eval"); os.makedirs(OUT, exist_ok=True)
SECTIONS = ["24h_m1", "24h_m2", "48h_m4", "48h_m5", "72h_m1", "72h_m2"]


def ari(a, b):
    t = pd.crosstab(np.asarray(a), np.asarray(b)).to_numpy().astype(float)
    c2 = lambda x: (x * (x - 1) / 2).sum()
    n = t.sum(); s, sa, sb = c2(t), c2(t.sum(1)), c2(t.sum(0)); e = sa * sb / (n * (n - 1) / 2)
    return np.nan if sa + sb == 2 * e else (s - e) / ((sa + sb) / 2 - e)


def best_dice(lab, inj):
    best = 0.0
    for k in pd.unique(lab):
        d = lab == k; best = max(best, 2 * (d & inj).sum() / (d.sum() + inj.sum()))
    return best


rows = []
for s in SECTIONS:
    f_ch = os.path.join(C, f"{s}_CHOIR.csv")   # a missing CHOIR file (task still running) gives NA rows
    ch = pd.read_csv(f_ch) if os.path.exists(f_ch) else None
    for K0 in [8, 12]:
        sp = pd.read_csv(os.path.join(D, f"{s}_K{K0}_spots.csv"))
        ws = pd.read_csv(os.path.join(C, f"{s}_K{K0}_wald_scshc.csv"))
        assert (ws.spot_id.values == sp.spot_id.values).all() and (ch is None or (ch.spot_id.values == sp.spot_id.values).all())
        inj = sp.injured.to_numpy().astype(bool)
        labs = {"SigDoTS": sp.domain.to_numpy(), "HC-Wald": ws.wald.to_numpy(), "scSHC": ws.scshc.to_numpy(),
                "CHOIR": ch.choir.astype(str).to_numpy() if ch is not None else np.full(len(sp), np.nan)}
        for m, lab in labs.items():
            if pd.isna(lab).all():
                rows.append(dict(section=s, K0=K0, method=m, K=np.nan, best_dice=np.nan, recovered=np.nan, ari_sigdots=np.nan, no_merging=np.nan)); continue
            K = len(pd.unique(lab))
            rows.append(dict(section=s, K0=K0, method=m, K=K, best_dice=best_dice(lab, inj), recovered=bool(best_dice(lab, inj) >= 0.5),
                             ari_sigdots=ari(lab, labs["SigDoTS"]),
                             no_merging=bool(K == len(np.unique(sp.candidate))) if m in ("HC-Wald", "scSHC") else np.nan))
ev = pd.DataFrame(rows); ev.to_csv(os.path.join(OUT, "competitors_runs.csv"), index=False)
summ = ev.groupby(["K0", "method"]).agg(median_K=("K", "median"), min_K=("K", "min"), max_K=("K", "max"),
                                        recovered=("recovered", "sum"), no_merging=("no_merging", "sum"),
                                        median_ari_sigdots=("ari_sigdots", "median")).reset_index()
summ.to_csv(os.path.join(OUT, "competitors_summary.csv"), index=False)
lines = []
for m in ["HC-Wald", "scSHC", "CHOIR"]:
    ok = True
    for K0 in [8, 12]:
        a = summ[(summ.K0 == K0) & (summ.method == "SigDoTS")].iloc[0]; b = summ[(summ.K0 == K0) & (summ.method == m)].iloc[0]
        ok &= bool(a.median_K < b.median_K and a.recovered >= b.recovered)
    lines.append(f"SigDoTS vs {m}: " + ("more parsimonious with equal or better recovery" if ok else "not (see table)"))
open(os.path.join(OUT, "reading.txt"), "w").write("\n".join(lines) + "\n")
pd.set_option("display.width", 250)
print(ev.round(3).to_string(index=False)); print(summ.round(3).to_string(index=False)); print("\n".join(lines))
