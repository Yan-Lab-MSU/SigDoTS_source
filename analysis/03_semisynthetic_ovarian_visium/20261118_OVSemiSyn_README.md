# 20261118 Ovarian semisynthetic study (SigDoTS) on HPCC

Moved from jsb1 (UCLA) to MSU HPCC on 18 Nov 2026. Design, status and to-do: Notion, SigDoTS · Milestones →
"Optional new results", section 1.

**Question.** At real tissue geometry and real sequencing depth, do SigDoTS (published kNN5 model, v0.2.5.2), scSHC and
HC-Wald keep false splits near 5% under the null, and how often does each recover the true domains? All three test the
same k-means candidates (K0 = 15).

## Layout (`/mnt/research/Yan_Lab/Projects/SigDoTS/`)

| Path | Contents |
| --- | --- |
| `scripts/20261118_v0.2.5.2_OVSemiSyn_Setup.R` | Stage 0: template from the real ovarian Visium section (truth contour, NB marginals, gene copula, spatial kernel) and checks. Already run on jsb1; its output was copied here. |
| `scripts/20261118_v0.2.5.2_OVSemiSyn_Run.R` | One call = generate + save + test datasets for one gamma and a range of replicates |
| `scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch` | Slurm array, one task per dataset (tasks 1-100 null; 101-130 gamma 0.25; 131-160 gamma 0.5; 161-190 gamma 1) |
| `scripts/20261118_v0.2.5.2_OVSemiSyn_Diag.R` + `_Diag_array.sbatch` | The three null diagnostics fixed before the null results (run because SigDoTS split 90/100 main nulls): tasks 1-50 bridge (paper Poisson log-normal generator on the ovarian coordinates), 51-100 deep counts (library x100), 101-150 fixed depth (every spot at 24,555); outputs `runs/{d1_bridge,d2_deep,d3_fixeddepth}/` |
| `scripts/20261118_v0.2.5.2_OVSemiSyn_Summary.R` | Null false-split rates (Clopper-Pearson) with the pre-set readings, and power tables; writes `results/.../summary/20261118_OVSemiSyn_{all_rows,null,power}.csv` |
| `scripts/20261118_v0.2.5.2_OVSemiSyn_NullSplitCheck.R` + `.sbatch` | Descriptive: what the null splits follow (depth, zero fraction, spatial coherence); writes `summary/20261118_NullSplitCheck_<set>.csv` |
| `scripts/20261118_install_R_packages.R` | Installs GpGp, scry, scSHC (igrabski/sc-SHC 2671f6ee), cpp11 0.5.5 and igraph 2.2.3 into `software/R-4.3.2_library`. igraph is pinned to jsb1's version because the module's igraph 1.5.1 fails with its Matrix 1.6-4 on sparse adjacency matrices (first smoke job 21324458) |
| `scripts/20261118_sigdots_v0.2.5.2_code/` | The paper's code, unchanged (md5 below); the runner sources it from here |
| `data/20261118_OVSemiSyn_inputs/` | Real-data inputs (copied from jsb1) |
| `results/20261118_v0.2.5.2_OVSemiSyn/setup/` | The template (`setup.rds`, `spatial_chol.rds`) and the setup checks, made on jsb1 |
| `results/20261118_v0.2.5.2_OVSemiSyn/{data,runs}/g<gamma>/` | Saved datasets (`unit_NNN.rds`) and per-dataset results (`rep_NNN.csv`, `rep_NNN_labels.rds`) |
| `results/20261118_v0.2.5.2_OVSemiSyn/logs/` | `setup*.log` (jsb1 runs), `slurm/` (array logs) |
| `software/R-4.3.2_library/` | Extra R packages; everything else comes from module `R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2` |

## Run

```bash
cd /mnt/research/Yan_Lab/Projects/SigDoTS
sbatch --array=1,161 scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch      # smoke: null rep 1 and gamma 1 rep 1
sbatch --array=1-100%50 scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch   # nulls
sbatch --array=101-190%50 scripts/20261118_v0.2.5.2_OVSemiSyn_array.sbatch # power
sbatch --array=1-150%50 scripts/20261118_v0.2.5.2_OVSemiSyn_Diag_array.sbatch # null diagnostics
module load R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2; Rscript scripts/20261118_v0.2.5.2_OVSemiSyn_Summary.R  # tables
```

Single-threaded BLAS (the sbatch exports OPENBLAS/FLEXIBLAS/OMP_NUM_THREADS=1; the runner stops otherwise). Every
dataset is saved before testing, so results can be re-derived from the saved data on any machine.

## Provenance (md5)

| File | md5 |
| --- | --- |
| `scripts/20261118_sigdots_v0.2.5.2_code/20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_p2000_wBaselineandWald.R` | 9b20c9d823c0dd89e56f0ce64b75f18f |
| `.../simulate_spatial_data_HC_v0.2.3_SimulatePoisson_20260409.R` | f937dc62d9f006b3d78129a7f218005d |
| `.../spaSigClust_core_v0.2.5.2.R` | ecea007521048784f303734b3d549b25 |
| `.../spaSigClust_core_v0.2.5.2HC_wrapper.R` | 54e1f691f8b7c19075ba3b2aa8df6beb |
| `.../spaSigClust_core_v0.2.5.2HC_tree_utils.R` | 98042a563be651c1b12774cb30d682f8 |
| `.../spaSigClust_core_v0.2.5.2HC_bayesspace_utils.R` | 31bea832c06338a27688eb8b33bbce75 |
| `data/.../prepared_inputs.rds` (jsb1 task-20 `OV_Visium_grid_v2/K15`) | a0840ff8ca9f8e43c7544cdc489e95b8 |
| `data/.../Visium_FFPE_Human_Ovarian_Cancer_filtered_feature_bc_matrix.h5` (Feiyu's bundle) | 9fc0d49dc65156506925e36b9638b3d6 |
| `data/.../abundance_per_spot.csv` (Feiyu's publication figures) | 2c07c1dcb9c3bc83e1fc738cc18a231a |
| `results/.../setup/setup.rds` | e6851e77364b8d006c0711245729e6d7 |
| `results/.../setup/spatial_chol.rds` | 96fa062b301a1cb6fcd6eccfdf7f9cf0 |
| `results/.../setup/gen_one_source.txt` | ec8fe7c3de60970b7bbaa107ad84064e |

Note: R 4.3.2 / FlexiBLAS here vs R 4.5.2 with an R 4.2 library on jsb1, so datasets generated here can differ in the
last digits from jsb1 ones with the same seed. The study uses only datasets generated on HPCC; jsb1's two smoke datasets
(`data/g000|g100/unit_001.rds` on jsb1) are not part of it.
