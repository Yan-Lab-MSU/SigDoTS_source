# 06 Ovarian cancer Visium HD: Fig. 6

Machine: Linux server, 40 cores. Code: `sigdots_core/v0.2.4/`.

Data: SPATCH ovarian cancer FFPE Visium HD (8 µm bins) with the H&E image, SPATCH cell-type annotations and the adjacent-section CODEX (`data/README.md`).

| Order | Script | Role |
| --- | --- | --- |
| 1 | `20260625_v0.2.4_VisiumHD_OV_00_select_ROI.R` | region of interest |
| 2 | `20260625_v0.2.4_VisiumHD_OV_SpatialSHC_ROI_BANKSY.R` | preprocessing, BANKSY K₀ = 15 on 13,690 bins, SigDoTS |
| 3 | `20260625_v0.2.4_VisiumHD_OV_biological_verification.R` | cell-type annotation, markers, CODEX |
| 4 | `analysis/06_07_node_retest/` | node D6 (panel j) |
| 5 | `figures/fig6/` | figure scripts |

Run settings:
- QC: at least 100 UMI and 50 genes per bin; genes detected in at least 10 bins;
- 2,000 standardized highly variable genes;
- BANKSY λ = 0.2, k_geom = 18, 20 PCs;
- k_nn = 30; 20 PCs for the tree;
- minimum node and child sizes 40 and 20;
- bootstrap with 20–120 null replicates; seed 1.

[To add: the region-of-interest file used by step 2.]
