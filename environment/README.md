# Software environments

These versions were read on 24 Nov 2026 from the environments the analyses ran in.
- **HPCC:** these libraries were built on 18 Nov 2026 for the HPCC runs, so they match the versions used.
- **Linux server:** the June 2026 runs (Figs. 4, 6, 7) may have used earlier versions of some packages. Those versions were not recorded at run time.

## Linux server (Figs. 1 a–b, 2 a–h, 3, 4, 6, 7)

- **OS:** Ubuntu 20.04.6 LTS, kernel 5.4.
- **R:** R 4.5.2 (2025-10-31), OpenBLAS (pthread); run with one BLAS thread.

| R package | Version | R package | Version |
| --- | --- | --- | --- |
| Banksy | 1.4.0 | spatialLIBD | 1.20.1 |
| irlba | 2.3.7 | scSHC | 0.1.0 |
| Matrix | 1.7-5 | DR.SC | 3.7 |
| GpGp | 1.0.0 | mclust | 6.1.2 |
| SingleCellExperiment | 1.30.1 | aricode | 1.0.3 |
| SpatialExperiment | 1.18.1 | ggplot2 | 4.0.2 |
| scran | 1.36.0 | patchwork | 1.3.2 |
| scuttle | 1.18.0 | ggraph / tidygraph | 2.2.2 / 1.3.1 |
| reticulate | 1.46.0 | data.table | 1.18.2.1 |

**Python** (conda environment used for cell2location and for reading `.h5ad` files through reticulate): Python 3.10.20, cell2location 0.1.5, scvi-tools 1.3.3, torch 2.5.1, anndata 0.11.4, scanpy 1.11.5, numpy 2.2.6, pandas 2.3.3.

## MSU HPCC

- **OS:** Ubuntu 22.04.5 LTS, Slurm.
- **Two R environments:**
  - R 4.5.1: module `R-bundle-CRAN/2025.10-foss-2025a` with the library from `20261118_install_R_packages_R451.R`. Used for Fig. 5 and the scalability runs.
  - R 4.3.2: module `R-bundle-Bioconductor/3.18-foss-2023a-R-4.3.2`. Used for Fig. 2 i–m. These runs used k-means candidates, so Banksy is not needed.

| R package | R 4.5.1 | R 4.3.2 |
| --- | --- | --- |
| Banksy | 1.4.0 | — |
| irlba | 2.3.7 | 2.3.5.1 |
| Matrix | 1.7-4 | 1.6-4 |
| GpGp | 1.0.0 | 1.0.0 |
| SingleCellExperiment | 1.32.0 | 1.24.0 |
| SpatialExperiment | 1.20.0 | 1.12.0 |
| scran | 1.38.1 | 1.30.2 |
| scuttle | 1.20.0 | 1.12.0 |
| scSHC | 0.1.0 | 0.1.0 |
| CHOIR | 0.3.0 | — |
| Seurat | 6.0.0 | 5.0.1 |
| ggplot2 | 4.0.0 | 4.0.3 |
| data.table | 1.18.6.1 | 1.14.10 |
| mclust | 6.1.4 | 6.0.1 |
| aricode | 1.1.0 | 1.0.3 |

## macOS workstation (evaluation for Fig. 5; plotting and assembly)

- **OS:** macOS 26.6.2.
- **R:** R 4.4.2 with ggplot2 3.5.2, patchwork 1.3.0, gtable 0.3.6 and data.table 1.17.0.
- **Python:** Python 3.13.5 with numpy 2.1.3, pandas 2.2.3, scipy 1.15.3, h5py 3.12.1 and Pillow 11.1.0.
- **TeX Live 2024:** pdfTeX 1.40.26, pdfcrop.
