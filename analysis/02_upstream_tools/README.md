# 02 Upstream domain-detection methods: Fig. 3 a–e

Run scripts for:
- the global-null runs: 100 datasets per method (BANKSY, DR-SC, k-means; K₀ = 10), run 19 Oct 2026:
  `20261019_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_DifferentUpstreamTools_Rep100_wDRSC_NLarge.R`;
- the three-domain runs: 10 datasets per method, run 24 Aug 2026:
  `20260824_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_DifferentUpstreamTools_wDRSC_NLarge.R`.

Both use v0.2.5.2 (`sigdots_core/v0.2.5.2/`, simulator `sigdots_core/simulator/`) with Monte Carlo bootstrap p-values, on a 50 × 40 lattice with 2,000 genes and 300 signal genes.

Global-null runs, in order (server, R with one BLAS thread):
1. Dataset 1 alone: `REP_START=1 REP_END=1 Rscript 20261019_..._NLarge.R`.
2. Datasets 2–100 in 25 parallel shards: `bash 20261019_run_null_shards.sh v0.2.5.2 2 100 25`.
3. Summary: `Rscript 20261019_..._NLarge.R` without `REP_START`/`REP_END`; finished datasets are read from the checkpoint folder.

`SCRIPTS_DIR` and `OUTPUT_ROOT` at the top of the global-null script point to the original server; edit them before running. The three-domain script sources the SigDoTS files by name and writes to `../results`, so it runs from the folder that holds the SigDoTS code.

Plotting: `figures/fig3/20261123_v0.2.5.2_Fig3ae_UpstreamTools_n2000_Plot.R`.
