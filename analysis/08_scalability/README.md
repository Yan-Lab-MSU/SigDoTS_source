# Runtime and peak memory against lattice size (Supplementary Fig. 1 a)

SigDoTS (v0.2.5.2), HC-Wald and scSHC on the three-domain lattice alternative of the Fig. 2 simulations
(200 signal genes, 2,000 genes, δ = 1.3), at 400, 900, 1,600, 2,500, 5,041 and 10,000 spatial units, two datasets
per size. Every method runs on one core in its own R process. Time is the wall-clock time of the method call; peak
memory is the R process's high-water mark (VmHWM).

## Files

| File | Role |
| --- | --- |
| `config.R` | Settings: design, seeds, method parameters, paths |
| `common.R` | Shared helpers |
| `prepare.R` | Writes the design table, source checksums and package versions |
| `submit.sh` | Submits the Slurm arrays and the summary job |
| `run_timing.slurm`, `step.sh`, `memsampler.sh` | One dataset per array element; each stage in its own step, with memory read every 0.01 s |
| `run_step.R` | One stage: generate the data, or run SigDoTS, HC-Wald or scSHC |
| `methods_from_20260826.R` | HC-Wald, scSHC and ARI helpers from the Fig. 2 simulation script |
| `run_summary.slurm` | Runs `collect.R`, `summarize_traces.R` and `makeplot_panel_i.R` |
| `collect.R` | Per-dataset and summary tables; run checks |
| `summarize_traces.R` | Memory-trace summary; checks that one process holds the memory |
| `makeplot_panel_i.R` | The figure panel and its source data |

The SigDoTS code and the simulator are read from `../../sigdots_core/v0.2.5.2/` and `../../sigdots_core/simulator/`
and checked by md5 before every run.

## Run

From this folder, on a Slurm cluster:

```bash
module load R-bundle-CRAN/2025.10-foss-2025a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla prepare.R
bash submit.sh
```

Optional environment variables:
- `SIGDOTS_R_LIB`: an R library searched first (for scSHC 0.1.0 and igraph >= 2).
- `SCALABILITY_OUT`: the output folder (default `output/` here).

`run_timing.slurm` requests `--constraint=amd24` (the node type used for the paper); change it on other clusters.
SigDoTS on one core at 10,000 units takes about one hour.

Outputs: `tables/timing_summary.csv` (means and s.d. per method and size), `tables/timing_per_dataset.csv`,
`tables/accuracy_per_dataset.csv`, `validation/` (run checks) and `figures/Fig2i_timing_v0.2.5.2_q200_square_onecore*`.

## Run used in the paper

MSU HPCC, R 4.5.1, 24 Nov 2026: Slurm arrays 21700761 (datasets 1-10) and 21700762 (datasets 11-12), summary job
21700763. All run checks passed.

These are the scripts of that run with three changes: comments shortened, a comparison with an earlier benchmark run
removed, and paths made relative to this repository. Checked on MSU HPCC on 26 Nov 2026:
- `collect.R`, `summarize_traces.R` and `makeplot_panel_i.R` on the original run's records give byte-identical tables
  and figure source data, and the same figure apart from the PDF creation date;
- a fresh run of dataset 1 gives the same simulated data (md5) and the same K, ARI and p-values for all three methods.
