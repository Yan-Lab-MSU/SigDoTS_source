# 04 Human DLPFC: Fig. 4

Machine: Linux server, 40 cores. Code: `sigdots_core/v0.2.4/`.

Data are read with `spatialLIBD::fetch_data("spe")` inside each script (sections 151673–151676, manual layer annotations).

Settings:
- log counts per 10,000; top 2,000 highly variable genes (`scran::modelGeneVar`);
- BANKSY candidates;
- k_nn = 6; 15 principal components;
- minimum node and child sizes 20 and 8;
- bootstrap with 20–120 null replicates; seed 1.

| Order | Script | Panels |
| --- | --- | --- |
| 1 | `20260625_v0.2.4_DLPFC_Task3_Discovery_LAYER6_BANKSY.R` | Layer 6 of the four sections, BANKSY K₀ = 3, SigDoTS and scSHC (input for a–g) |
| 2 | `20260625_v0.2.4_DLPFC_Task3_PositiveControl_marker_programs_verification.R` | a–g: maps, testing trees, marker dot plot, depth modules, gene maps |
| 3 | `20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_Replicate151673_BANKSY_remakeFigure.R` | Layer 3 interior of 151673 (depth 0.25–0.75), K₀ = 2, 3, 4; draws h |
| 4 | `20260625_v0.2.4_DLPFC_Task2_NegaticeControl_LAYER3_BANKSY_K_sweep_scSHC.R` | j: the K₀ sweep trees with scSHC, from step 3's results; uses the scSHC helpers in `20260625_v0.2.4_DLPFC_Task2_NegaticeControl_LAYER3_BANKSY.R` |
| 5 | `20260625_v0.2.4_TrackA_cell2location_DLPFC_full_celltype.py` | cell2location with the spatialDLPFC snRNA-seq reference |
| 6 | `20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_cell2location_Figure3.R` | i: cell-type pies |

"Negatice" is in the original file names.

The entropy values H_l and H_g in panel i were added in Illustrator; their computation is [to add].
