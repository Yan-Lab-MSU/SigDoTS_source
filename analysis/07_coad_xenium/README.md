# 07 Colorectal adenocarcinoma Xenium 5K: Fig. 7

Machine: Linux server, 40 cores. Code: `sigdots_core/v0.2.4/`.

Data: SPATCH COAD Xenium 5K with the H&E image, SPATCH cell-type annotations and the adjacent-section CODEX (`data/README.md`).

Settings:
- log counts per million; 2,000 highly variable genes by LOESS residual variance, z-scored;
- BANKSY K₀ = 15;
- k_nn = 30; 20 principal components;
- minimum node and child sizes 200 and 100;
- bootstrap with 20–120 null replicates; seed 1;
- deep nodes re-tested with the replicate budget, and nodes 22 and 23 with an attempt cap of 10 × B (`analysis/06_07_node_retest/`).

## Order

1. `20260625_v0.2.4_Xenium5K_COAD_00_select_ROI.R` (region of interest).
2. `20260625_v0.2.4_Xenium5K_COAD_SpatialSHC_ROI_BANKSY.R` (preprocessing, BANKSY, SigDoTS).
3. `analysis/06_07_node_retest/`: nodes 24 and 25, then nodes 22 and 23, then `20261125_v0.2.5.2_COAD12_FigureInputs.R`. The 12 domains D1–D12 are nodes 3, 4, 5, 15, 16, 17, 2, 21, 14, 1, 13 and 10.
4. `20261119_v0.2.4_Xenium5K_COAD_biological_verification.R`, run on the 12-domain `core_export/`: SPATCH annotations; CODEX matched by cell ID or nearest neighbour within 4 pixels; markers.
5. Figure scripts in `figures/fig7/` (panel map in the top-level README).
