# 03 Semisynthetic data on the ovarian cancer Visium section: Fig. 2 i–m

Machine and code:
- MSU HPCC (Slurm), R 4.3.2 (module `R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2`).
- Code: `sigdots_core/v0.2.5.2/`; each runner checks the md5 of the core and wrapper.
- `20261118_OVSemiSyn_README.md` describes the design, inputs and checks in full.

Base data: 10x Visium FFPE human ovarian cancer (3,455 spots, 2,000 genes; `data/README.md`), with three true regions defined from cell-type abundances. All three methods test the same k-means candidates (K₀ = 15).

## Scenarios

| Scenario | Model | Null datasets | Power datasets |
| --- | --- | --- | --- |
| 1 | Poisson log-normal at high depth | `20261118_v0.2.5.2_OVSemiSyn_Diag.R` (d = 1, replicates 1–50) and `20261119_v0.2.5.2_OVSemiSyn_Layer1.R` (51–100) | `..._Layer1.R` |
| 2 | Poisson log-normal at Visium depth | `20261119_v0.2.5.2_OVSemiSyn_Layer1b.R` (`gen`) | same |
| 3 | negative binomial with the section's gene means, variances and library sizes | `20261118_v0.2.5.2_OVSemiSyn_Run.R` | same |

`20261118_v0.2.5.2_OVSemiSyn_Setup.R` builds the template and ground truth for all scenarios.

## Order

1. `Setup`.
2. Generate data: `Run`, `Diag`, `Layer1`, `Layer1b` (`*_array.sbatch`; gates `*_gate.sh`).
3. `20261119_v0.2.5.2_OVSemiSyn_PrepSelect.R` (+ `.sh`) chooses the input (spatially smoothed principal components of Pearson residuals) on development data.
4. `20261119_v0.2.5.2_OVSemiSyn_RunPrep.R` (`_Prep_array.sbatch`) runs SigDoTS, HC-Wald and scSHC on the chosen input.
5. `20261118_v0.2.5.2_OVSemiSyn_Summary.R runs_prep/PRsp` gives the rows behind panels k and m.
6. `20261119_v0.2.5.2_OVSemiSyn_FigData.R` (`.sbatch`) gives the inputs for panels i, j and l.

Then plot with `figures/fig2/20261119_OVSemiSyn_Figures_makeplot.R`.

## Seeds

- Scenario 3: 20261118 + 10,000 × round(100γ) + replicate.
- Scenarios 1 and 2, null: 20261118 + 10,000 × 901 + replicate.
- Scenarios 1 and 2, power: 20261118 + 10,000 × (1,000 + round(100γ)) + replicate.

γ is the region contrast.
