# 01 Lattice simulations: Fig. 2 a–h and Fig. 3 f–l

Machine: Linux server. Code: `sigdots_core/v0.2.5.2/` and `sigdots_core/simulator/`.

## Setup shared by all runs

- Lattice: 50 × 40 (2,000 spatial units).
- Expression: 2,000 genes, 200 of them signal genes.
- Spatial covariance: Matérn 3/2 with length scale ℓ = kNN5.
- Testing: bootstrap with 10–50 null replicates per node; α = 0.05.
- Dataset seeds:
  - global null: 240406 + replicate;
  - alternatives: 240406 + 10,000 × round(100δ) + replicate;
  - uneven sizes: 240406 + 10,000 × n₁ + replicate.

  Within a dataset, the latent field, method and counts use that seed + 1, + 2 and + 3.

## Runs (26 Aug 2026)

| Script | Datasets | Used in |
| --- | --- | --- |
| `20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_p2000_wBaselineandWald.R` | 100 global-null, K₀ = 5 | Fig. 2 a, b |
| `..._ALT_p2000_wBaselineandWald.R` | 40 three-domain, δ = 1.3, K₀ = 5 | Fig. 2 c–f |
| `..._ALT_p2000_wBaselineandWald_Kture=5.R` | 40 five-domain, K₀ = 8 | Fig. 2 g |
| `..._ALT_p2000_wBaselineandWald_varyDelta.R` | 10 per δ = 0.9–1.7 | Fig. 2 h |
| `..._ALT_p2000_wBaselineandWald_UnevenSize.R` | 40 per n₁ = 6–36 | Fig. 3 i–l |

Each script runs SigDoTS, HC-Wald and scSHC on the same candidate domains.

## K₀ sweep (17 Nov 2026; Fig. 3 f–h)

1. `20261114_v0.2.5.10_Fig2Synthetic.R` with `20261114_v0.2.5.10_Fig2Synthetic_launch.sh data` saves the 26 Aug null and three-domain datasets. Run it with the BLAS thread variables unset; only its data step is used.
2. `20261117_v0.2.5.2_Sim2000.R` tests them with K₀ = 4, 6, 9, 12 and 18:
   - `20261117_launch_Sim2000.sh` (`k0sweep null`) gives Fig. 3 f, g;
   - `20261117_launch_Sim2000_K0Labels.sh` (`k0labels three`) gives Fig. 3 h.
3. `20261117_v0.2.5.2_Sim2000_K0PlotInput.R` writes the plot inputs.
4. `20261117_v0.2.5.2_Sim2000_Summary.R` summarises the runs.

The method seed is the dataset seed + 100 + K₀.
