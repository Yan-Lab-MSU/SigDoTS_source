# 05 Mouse liver after acetaminophen injury: Fig. 5

Machine and code:
- MSU HPCC (Slurm), R 4.5.1: module `R-bundle-CRAN/2025.10-foss-2025a`, library installed by `environment/20261118_install_R_packages_R451.R`.
- Code: `sigdots_core/v0.2.5.2_fast/`, with `options(sigdots.fast = TRUE)`.
- The evaluation scripts (`*.py`) ran on macOS on copies of the HPCC results.

Data (`data/README.md`):
- injured sections 24h_m1, 24h_m2, 48h_m4, 48h_m5, 72h_m1 and 72h_m2: Zenodo 6035873;
- healthy sections: GEO GSE192741 and GSE236424.

SigDoTS settings:
- k-means candidates, K₀ = 4, 8, 12 (the figure uses 8);
- k_nn = 6; 15 principal components;
- minimum node and child sizes 20 and 8;
- bootstrap with 20–120 null replicates; α = 0.05; seed 1.

## Order

1. Injured sections:
   - `20261119_LiverAPAP_Prepare.R`;
   - `20261119_LiverAPAP_Run.R` (Slurm array: `_array.sbatch`, `_submit.sh`);
   - `20261119_LiverAPAP_Eval.py`.
2. Healthy sections:
   - `20261120_LiverBaseline_Prepare.R` (also computes the zonation score);
   - `20261120_LiverBaseline_Run.R` (`_array.sbatch`, `_submit.sh`);
   - `20261120_LiverBaseline_Eval.py`.
3. Zonation: `20261120_LiverAPAP_ZonationCheck.py`. Its landmark genes are from Ben-Moshe et al., Table S3A.
4. Competitors:
   - `20261120_LiverAPAP_Competitors_Run.R` (`_array.sbatch`) runs HC-Wald, scSHC and CHOIR on 48h_m5 and the other sections. HC-Wald code comes from `analysis/01_simulations/..._ALT_p2000_wBaselineandWald.R`; scSHC code from `analysis/04_dlpfc/..._Task3_Discovery_LAYER6_BANKSY.R`.
   - `20261120_LiverAPAP_Competitors_Eval.py`.
5. Figure: `figures/fig5/`. Run `20261120_LiverAPAP_MarkerGenes_extract.py` first, then `20261120_LiverAPAP_MainFigure_makeplot.R`.

Slurm jobs:

| Run | Job IDs |
| --- | --- |
| Injured sections | 21422587 (prepare), 21422588 (smoke test), 21422589 (array) |
| Healthy sections | 21449106, 21449107, 21449108 |
| Competitors | 21446843, 21449829 |

CHOIR did not finish on 72h_m1 within the time limit.
