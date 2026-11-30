# SigDoTS_source: code to reproduce the analyses and figures of the SigDoTS paper

This repository holds the code behind every analysis and main figure in:

> H. Wang\*, F. Cao\*, H. Shen, Y. Liu and G. Yan (2026). Statistical significance testing for spatial domain detection in spatial transcriptomics. *bioRxiv*. https://doi.org/10.64898/2026.11.07.765075 (\*equal contribution)

This citation will be updated to the journal article on publication.

SigDoTS (statistical Significance testing for Domain deTection in Spatial transcriptomics) is a hypothesis-testing framework for spatial domain detection. It tests the candidate domains of any upstream domain-detection method hierarchically, deciding which to retain and which to merge, with family-wise error control. It accounts for gene–gene covariance and spatial dependence, and computes p-values by rerunning the upstream pipeline on datasets simulated under the fitted single-domain null.

| What you want | Where |
| --- | --- |
| Use SigDoTS on your own data | The R package: https://github.com/Yan-Lab-MSU/SigDoTS (version 0.3.0). Its tutorials at https://yan-lab-msu.github.io/SigDoTS/ cover installation and a demo on example data, with expected output and run times. |
| Reproduce the paper | This repository. The version of record is archived on Zenodo: [DOI to add] |

Contents:

- [Repository layout](#repository-layout)
- [SigDoTS code versions used in the paper](#sigdots-code-versions-used-in-the-paper)
- [System requirements](#system-requirements)
- [Installation](#installation)
- [Reproducing the figures](#reproducing-the-figures)
- [Figure-to-code map (main figures)](#figure-to-code-map-main-figures)
- [Data](#data)
- [Licence and citation](#licence-and-citation)

## Repository layout

```
SigDoTS_source/
├── README.md                     this file
├── MANIFEST.tsv                  every file: md5, the machine and path where it ran, what it is used for
├── sigdots_core/                 the SigDoTS code exactly as used in the paper
│   ├── v0.2.4/                   real-data runs of June 2026 (Figs. 4, 6, 7)
│   ├── v0.2.4.1/                 upstream clustering helpers used by the Fig. 1 script
│   ├── v0.2.5.2/                 reference implementation of the published model (Figs. 2, 3)
│   ├── v0.2.5.2_fast/            same model, faster linear algebra = R package 0.3.0 (Fig. 5; whole-section run)
│   └── simulator/                lattice simulator (Figs. 2, 3)
├── utils/hctree_plot.R           testing-tree plots (Fig. 2 e, Fig. 3 k)
├── analysis/                     data generation, SigDoTS and competitor runs, evaluation
│   ├── 01_simulations/           Fig. 2 a–h; Fig. 3 f–l
│   ├── 02_upstream_tools/        Fig. 3 a–e
│   ├── 03_semisynthetic_ovarian_visium/   Fig. 2 i–m
│   ├── 04_dlpfc/                 Fig. 4
│   ├── 05_liver_apap/            Fig. 5
│   ├── 06_ovarian_visium_hd/     Fig. 6
│   ├── 06_07_node_retest/        Figs. 6 j and 7: re-test of deep nodes with the replicate budget
│   ├── 07_coad_xenium/           Fig. 7
│   └── 08_scalability/           Supplementary Fig. 1 a: runtime and peak memory against lattice size
├── figures/fig1 … fig7/          plotting and assembly scripts, one folder per main figure
├── data/README.md                where to download each dataset
└── environment/                  software versions on each machine; R package installers
```

Scripts keep the file names they had when they ran. Each name starts with the date of the analysis and, for most, the SigDoTS version (`YYYYMMDD_v<version>_<study>_<step>`), so the code here can be matched to the logs and results of the original runs.

## SigDoTS code versions used in the paper

The method was developed over several versions. All versions in this table implement the same published model: Matérn 3/2 spatial covariance with length scale set to the median distance to the fifth-nearest spatial unit, gene covariance estimated about the tested node's mean, and Monte Carlo bootstrap p-values. They differ in implementation details. Each analysis was run once, with the version below.

| Version | Folder | Used for |
| --- | --- | --- |
| v0.2.4 | `sigdots_core/v0.2.4/` | DLPFC (Fig. 4), ovarian cancer Visium HD (Fig. 6), COAD Xenium ROI (Fig. 7) |
| v0.2.4 with the v0.2.5.2 replicate budget | `analysis/06_07_node_retest/` (patches the v0.2.4 wrapper at run time; the patched wrapper is saved there as `engine_v0.2.4_wrapper_validbudget.R`) | Node D6 in Fig. 6 j; in Fig. 7, nodes 24 and 25 and their subtrees, then nodes 22 and 23 and their subtrees with an attempt cap of 10 × B |
| v0.2.5.2 | `sigdots_core/v0.2.5.2/` | Simulations and semisynthetic data (Figs. 2, 3) |
| v0.2.5.2 fast | `sigdots_core/v0.2.5.2_fast/` with `options(sigdots.fast = TRUE)` | Mouse liver (Fig. 5); whole COAD Xenium section (Supplementary Fig. 1) |

**v0.2.5.2 fast** computes the same estimates and null distribution as v0.2.5.2 with fewer operations; `CHANGES.md` in that folder lists each change. For a given seed it draws different null replicates, so p-values match v0.2.5.2 in distribution, not digit for digit. The R package 0.3.0 uses these computations by default.

## System requirements

**Operating systems.** The analyses ran on three machines. `environment/README.md` gives the R and Python package versions on each.

| Machine | OS | Software | Used for |
| --- | --- | --- | --- |
| Linux server | Ubuntu 20.04.6 LTS | R 4.5.2 (OpenBLAS); Python 3.10 (cell2location 0.1.5, anndata) | Figs. 1 a–b, 2 a–h, 3, 4, 6, 7 |
| Michigan State University HPCC | Ubuntu 22.04.5 LTS, Slurm | R 4.5.1 (module `R-bundle-CRAN/2025.10-foss-2025a`) for Fig. 5 and the scalability runs; R 4.3.2 (module `R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2`) for Fig. 2 i–m | Figs. 2 i–m, 5 |
| macOS workstation | macOS 26.6 | R 4.4.2; Python 3.13 (numpy, pandas, scipy, h5py, Pillow); TeX Live 2024 (`pdflatex`, `pdfcrop`) | evaluation for Fig. 5; plotting and assembly of Figs. 2, 3, 5 |

**Main R packages.** Banksy 1.4.0, irlba 2.3.7, Matrix, GpGp 1.0.0, SingleCellExperiment, SpatialExperiment, scran, scuttle, spatialLIBD 1.20.1, scSHC 0.1.0, DR.SC 3.7, CHOIR 0.3.0, Seurat 6.0.0, ggplot2, patchwork, ggraph.

**Hardware.** No special hardware is needed. Resources used in the paper:
- Real-data runs used 40 cores on one node.
- Each simulated dataset needs one core.
- The whole COAD Xenium section (365,416 cells) took 33 h on one node with eight parallel workers, using up to 92 GiB of memory per worker.

## Installation

```bash
git clone https://github.com/Yan-Lab-MSU/SigDoTS_source.git
cd SigDoTS_source
```

Install the R packages with `environment/20261118_install_R_packages_R451.R`, after editing the library path at its top; it lists the Bioconductor and CRAN packages and pins Banksy 1.4.0 and irlba 2.3.7. The scripts do not need to be installed: each sources the SigDoTS code in `sigdots_core/` directly.

Typical install time on a desktop computer: [to measure].

## Reproducing the figures

**Scripts are kept as they were run.**
- Scripts are unchanged from the runs that produced the figures. MANIFEST.tsv gives each file's md5 and original location.
- Paths at the top of each script point to the original machines: `PROJECT_ROOT = /home/guanao/Projects/spaSigClust` on the Linux server, `/mnt/research/Yan_Lab/Projects/SigDoTS` on HPCC. Edit that block before running.
- Exception: `analysis/08_scalability/` has shortened comments and paths relative to this repository. Its README lists the changes and the checks that its outputs are unchanged.

**Steps for each figure.** These are in the [Figure-to-code map](#figure-to-code-map-main-figures):
1. Download the data (`data/README.md`).
2. Run the analysis scripts in the order listed.
3. Run the figure scripts on their outputs.

Each analysis folder has a README with the commands, run order, settings and Slurm job IDs.

**Seeds.** All runs use fixed seeds, given in each script header.
- Lattice simulations: dataset seeds are 240406 + replicate (global null) and 240406 + 10,000 × round(100δ) + replicate (alternatives).
- Within each dataset, the latent field, method and counts use that seed + 1, + 2 and + 3.

**Threads.** Run R with one BLAS thread (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`) and parallelise over datasets or null replicates, as in the paper. The saved lattice datasets of 26 Aug 2026 are reproduced exactly only with these variables unset (header of `analysis/01_simulations/20261117_v0.2.5.2_Sim2000.R`).

**Figure assembly.** Figs. 3 and 5 were assembled by code. Figs. 1, 2, 4, 6 and 7 were assembled in Adobe Illustrator from the panel PDFs the scripts write. `figures/README.md` lists every change made there [to add], for example label wording and adjusted p-values typed onto panels.

## Figure-to-code map (main figures)

Folders: `A` = `analysis/`, `F` = `figures/`, `C` = `sigdots_core/`. "Server" is the Linux server above, and "HPCC" is MSU HPCC. Items marked [to add] are still missing.

### Figure 1: overview of SigDoTS

The figure was assembled in Adobe Illustrator.
- Panel c is a schematic.
- Panels a and b show example simulated data, drawn by `F/fig1/20260727_spaSigClustHC_v0.2.4.1_SimulationPoisson_NULL_p2000_Figure1_Visulization.R` and `F/fig1/20260728_spaSigClustHC_v0.2.4.1_Figure1B_RenderOnly.R`. They were then edited in Illustrator: a BayesSpace map was removed from a, and b was rearranged.

`figures/fig1/README.md` has more detail.

### Figure 2: domain recovery and null calibration (simulations and semisynthetic data)

| Panels | Analysis (in order) | Figure script | Version, machine |
| --- | --- | --- | --- |
| a, b | `A/01_simulations/20260826_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_p2000_wBaselineandWald.R` (100 global-null datasets) | `F/fig2/20261117_v0.2.5.2_Fig2_Fig3il_n2000_makeplot.R` | v0.2.5.2; server |
| c, d | `A/01_simulations/..._ALT_p2000_wBaselineandWald.R` (40 three-domain datasets) | same | v0.2.5.2; server |
| e | same run (replicate 1, δ = 1.3) | `F/fig2/20261124_v0.2.5.2_SimTestingTrees_hctree.R` (uses `utils/hctree_plot.R`) | v0.2.5.2; server |
| f | same run | `F/fig2/20261124_v0.2.5.2_Fig2fgh_resize_makeplot.R` | v0.2.5.2; server |
| g | `A/01_simulations/..._ALT_p2000_wBaselineandWald_Kture=5.R` (40 five-domain datasets) | same as f | v0.2.5.2; server |
| h | `A/01_simulations/..._ALT_p2000_wBaselineandWald_varyDelta.R` (10 datasets per δ) | same as f | v0.2.5.2; server |
| i–m | `A/03_semisynthetic_ovarian_visium/`: `Setup` → data and runs (`Run`, `Diag`, `Layer1`, `Layer1b`) → preprocessing choice (`PrepSelect`) → SigDoTS, HC-Wald and scSHC on Pearson residuals (`RunPrep`) → `Summary`; figure inputs `FigData` | `F/fig2/20261119_OVSemiSyn_Figures_makeplot.R` (its output files Fig2j, Fig2k, Fig2mn top, Fig2l and Fig2mn bottom are panels i, j, k, l and m) | v0.2.5.2; HPCC (Slurm), plots on macOS |

**Assembly:** the panels were arranged in Illustrator (`fig2.pdf`). Then `F/fig2/Fig2_v4_splitF.tex` (pdflatex) replaced panels e–h with the files above, and `pdfcrop --margins 0` gave the final figure.

### Figure 3: robustness to upstream method, initial number of candidate domains and domain size

| Panels | Analysis (in order) | Figure script | Version, machine |
| --- | --- | --- | --- |
| a, b | `A/02_upstream_tools/20261019_spaSigClustHC_v0.2.5.2_SimulationPoisson_NULL_DifferentUpstreamTools_Rep100_wDRSC_NLarge.R` (100 global-null datasets per upstream method: BANKSY, DR-SC, k-means; K₀ = 10), in shards with `20261019_run_null_shards.sh` | `F/fig3/20261123_v0.2.5.2_Fig3ae_UpstreamTools_n2000_Plot.R` | v0.2.5.2; server |
| c–e | `A/02_upstream_tools/20260824_spaSigClustHC_v0.2.5.2_SimulationPoisson_ALT_DifferentUpstreamTools_wDRSC_NLarge.R` (10 three-domain datasets per upstream method) | same | v0.2.5.2; server |
| f, g | `A/01_simulations/20261114_v0.2.5.10_Fig2Synthetic.R` (saves the datasets of Fig. 2; data step only) → `20261117_v0.2.5.2_Sim2000.R k0sweep null` (`20261117_launch_Sim2000.sh`) → `20261117_v0.2.5.2_Sim2000_K0PlotInput.R` | `F/fig3/20261123_v0.2.5.2_Fig3fh_K0Sweep_n2000_Plot.R` | v0.2.5.2; server |
| h | `20261117_v0.2.5.2_Sim2000.R k0labels three` (`20261117_launch_Sim2000_K0Labels.sh`) → `..._K0PlotInput.R` | same | v0.2.5.2; server |
| i–l | `A/01_simulations/..._ALT_p2000_wBaselineandWald_UnevenSize.R` (40 datasets per n₁) | `F/fig3/20261123_v0.2.5.2_Fig3ijk_resize_makeplot.R` | v0.2.5.2; server |

**Assembly:** by code. `F/fig3/make_fig3_preview_v2.py` lays out the panels and writes `Fig3_layout_preview_v2.tex`, and pdflatex builds the figure.

### Figure 4: human DLPFC (negative and positive controls)

| Panels | Analysis | Figure script | Version, machine |
| --- | --- | --- | --- |
| a–d | `A/04_dlpfc/20260625_v0.2.4_DLPFC_Task3_Discovery_LAYER6_BANKSY.R` (Layer 6 of sections 151673–151676; BANKSY K₀ = 3; SigDoTS and scSHC) | `A/04_dlpfc/20260625_v0.2.4_DLPFC_Task3_PositiveControl_marker_programs_verification.R` | v0.2.4; server |
| e–g | same run | same script (markers and depth modules) | v0.2.4; server |
| h | `A/04_dlpfc/20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_Replicate151673_BANKSY_remakeFigure.R` (Layer 3 interior of 151673, K₀ = 2, 3, 4) | same script | v0.2.4; server |
| i | `A/04_dlpfc/20260625_v0.2.4_TrackA_cell2location_DLPFC_full_celltype.py` (cell2location) | `A/04_dlpfc/20260625_v0.2.4_DLPFC_Task2_NegativeControl_LAYER3_cell2location_Figure3.R` | Python, R; server |
| j | same K₀ sweep as h; scSHC helpers in `A/04_dlpfc/..._Task2_NegaticeControl_LAYER3_BANKSY.R` | `A/04_dlpfc/20260625_v0.2.4_DLPFC_Task2_NegaticeControl_LAYER3_BANKSY_K_sweep_scSHC.R` | v0.2.4; server |

**Assembly:** in Illustrator.

### Figure 5: mouse liver after acetaminophen injury

| Panels | Analysis (in order) | Figure script | Version, machine |
| --- | --- | --- | --- |
| a–e | Injured sections: `A/05_liver_apap/20261119_LiverAPAP_Prepare.R` → `_Run.R` (Slurm array, `_array.sbatch`, `_submit.sh`) → `_Eval.py`, `20261120_LiverAPAP_ZonationCheck.py`. Healthy sections: `20261120_LiverBaseline_Prepare.R` → `_Run.R` → `_Eval.py`. Competitors: `20261120_LiverAPAP_Competitors_Run.R` (HC-Wald, scSHC, CHOIR) → `_Competitors_Eval.py` | `F/fig5/20261120_LiverAPAP_MainFigure_makeplot.R` (with `20261120_LiverAPAP_fig_helpers.R`; panel c counts from `20261120_LiverAPAP_MarkerGenes_extract.py`) | v0.2.5.2 fast; HPCC, evaluation and plots on macOS |

The competitor run sources the HC-Wald code in `A/01_simulations/..._ALT_p2000_wBaselineandWald.R` and the scSHC code in `A/04_dlpfc/..._Task3_Discovery_LAYER6_BANKSY.R`.

Figure command: `Rscript 20261120_LiverAPAP_MainFigure_makeplot.R <injury results> <healthy results> <output dir> <marker counts csv>`.

**Assembly:** by code.

### Figure 6: ovarian cancer Visium HD

| Panels | Analysis (in order) | Figure script | Version, machine |
| --- | --- | --- | --- |
| a–c | `A/06_ovarian_visium_hd/20260625_v0.2.4_VisiumHD_OV_00_select_ROI.R` → `..._SpatialSHC_ROI_BANKSY.R` (BANKSY K₀ = 15 on 13,690 bins; SigDoTS) | `F/fig6/20260625_v0.2.4_VisiumHD_OV_RasterizedSelectedFigures.R`, which runs the panel code of `F/fig6/20260625_v0.2.4_VisiumHD_OV_MakeFigure1.R` with rasterized point layers | v0.2.4; server |
| d, f, g | `A/06_ovarian_visium_hd/..._biological_verification.R` (cell-type annotation, markers, CODEX) | `F/fig6/20260625_v0.2.4_VisiumHD_OV_MakeFigure1.R` | v0.2.4; server |
| e | same biological verification (27 Jun run) | `F/fig6/20261128_v0.2.3.2_VisiumHD_OV_MakeFigure1_PanelE_AbsZLegend.R --panel-i-only` (`20261128_v0.2.3.2_VisiumHD_OV_Fig6e_launch.sh`): the June panel code, sizing dots by \|z\|, with a size legend | v0.2.4 run; server |
| h, i, k | main run and biological verification | `F/fig6/20260625_v0.2.4_VisiumHD_OV_NegativControl_MakeFigure.R` (h through the rasterized script) | v0.2.4; server |
| j | `A/06_07_node_retest/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R` (`_launch.sh`) → `20261119_v0.2.5.2_FloorRerun_FigureInputs.R` | `F/fig6/20261119_v0.2.4_VisiumHD_OV_RasterizedSelectedFigures.R --nc-only` | v0.2.4 with replicate budget; server |

**Assembly:** in Illustrator.

### Figure 7: colorectal adenocarcinoma Xenium 5K

**Analysis, run in order:**
1. `A/07_coad_xenium/20260625_v0.2.4_Xenium5K_COAD_00_select_ROI.R`.
2. `..._SpatialSHC_ROI_BANKSY.R`: preprocessing, BANKSY K₀ = 15 and SigDoTS (v0.2.4).
3. `A/06_07_node_retest/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R` (`_launch.sh`): re-test of nodes 24 and 25 and their subtrees with the replicate budget.
4. `A/06_07_node_retest/20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap.R` (`_launch.sh`): re-test of nodes 22 and 23 and their subtrees with the same engine, settings and seeds, and an attempt cap of 10 × B. Nodes 22, 19 and 23 are rejected. Node 21 is not tested because one child has fewer than 100 cells.
5. `A/06_07_node_retest/20261125_v0.2.5.2_COAD12_FigureInputs.R`: writes the result object with these decisions (12 domains) to `core_export/`.
6. `A/07_coad_xenium/20261119_v0.2.4_Xenium5K_COAD_biological_verification.R --rds core_export/coad_xenium5k_results.rds`: cell-type annotation, CODEX and markers. This gives the numbers in the Results.

Machine: server.

| Panels | Figure script |
| --- | --- |
| a | `F/fig7/20261119_v0.2.4_Xenium5K_COAD_MakeFigure.R --panels A` |
| b (left) | `F/fig7/20261123_v0.2.4_Xenium5K_COAD_MakeFigure_PanelB_Reshade.R --panels B` (BANKSY candidate domains; independent of the SigDoTS decisions) |
| b (right), c, g | `F/fig7/20261127_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains.R --panels C,H,G3B` (`run_panels_12Domains.sh`) |
| d | `F/fig7/20261127_v0.2.4_Xenium5K_COAD_FigureI_expanded_refined_12Domains.R --gene-z-only` (`run_panels_12Domains.sh`) |
| e, f | `F/fig7/20261128_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains_PanelE_v4.R --panels G4,G5` (`20261128_v0.2.5.2_COAD_PanelE_v4_launch.sh`) |
| h, i | `F/fig7/20261127_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_12Domains.R` (`run_panels_12Domains.sh`) |

**Supplementary figures:**

| Figure | Script | Layout |
| --- | --- | --- |
| S19 (testing tree, Sankey) | `F/fig7/20261127_v0.2.4_Xenium5K_COAD_HCtree_12Domains.R` | `F/fig7/supplementary_layout/COAD_Supp_tree_sankey_20261127.tex` |
| S20 (candidate domains merged into D6) | `F/fig7/20261127_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_12Domains.R` | `F/fig7/supplementary_layout/COAD_Supp_MergedDomains_D6_20261127.tex` |

`run_panels_12Domains.sh` also draws e and f, but the paper uses the e and f drawn by the 28 Nov script.

**Assembly:** in Illustrator (main figure). The supplementary figures are built with pdflatex from the layout files; panel paths are relative to the original figure folder.

### Supplementary Fig. 1 a: runtime and peak memory against lattice size

| Panel | Analysis (in order) | Figure script | Version, machine |
| --- | --- | --- | --- |
| a | `A/08_scalability/`: `prepare.R` → `submit.sh` (Slurm: `run_timing.slurm` per dataset, then `run_summary.slurm`, which runs `collect.R` and `summarize_traces.R`) | `A/08_scalability/makeplot_panel_i.R` | v0.2.5.2; HPCC |

The commands and settings are in `analysis/08_scalability/README.md`.

## Data

All experimental datasets are public; `data/README.md` lists the sources and accession numbers. Simulated and semisynthetic datasets are regenerated by the scripts from fixed seeds.

## Licence and citation

- **Licence:** MIT; see `LICENSE`.
- **Citation:** if you use this code, please cite the paper above. `CITATION.cff` gives the citation in machine-readable form.
