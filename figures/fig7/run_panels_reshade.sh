#!/bin/bash
# 23 Nov 2026: re-shade candidates 9, 8, 6 in the merged-domain maps (v4), the Sankey + tree, and main panel b. One R process at a time, one BLAS thread.
cd /home/guanao/Projects/spaSigClust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2
CE=/home/guanao/Projects/spaSigClust/results/20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget/COAD/core_export
RES=/home/guanao/Projects/spaSigClust/results/20261123_v0.2.5.2_COADFigures_MergedDomainColours
mkdir -p $RES/logs $RES/figures/negative_control_reshade $RES/figures/main_panel_b_reshade
Rscript scripts/20261123_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_D5toD8_v4.R --rds $CE/coad_xenium5k_results.rds --core-dir $CE --bv-dir /home/guanao/Projects/spaSigClust/results/20261119_v0.2.5.2_FloorRerun_COADFigures/biological_verification --out-dir $RES/figures/negative_control_reshade > $RES/logs/nc_v4.log 2>&1
echo "nc_v4 exit $?" >> $RES/logs/run_panels_reshade.out
Rscript scripts/20261123_v0.2.4_Xenium5K_COAD_HCtree_D7D8_reshade.R > $RES/logs/hctree_reshade.log 2>&1
echo "hctree_reshade exit $?" >> $RES/logs/run_panels_reshade.out
Rscript scripts/20261123_v0.2.4_Xenium5K_COAD_MakeFigure_PanelB_Reshade.R --rds $CE/coad_xenium5k_results.rds --bv-dir /home/guanao/Projects/spaSigClust/results/20261119_v0.2.5.2_FloorRerun_COADFigures/biological_verification --fig-dir $RES/figures/main_panel_b_reshade --panels B > $RES/logs/panel_b_reshade.log 2>&1
echo "panel_b_reshade exit $?" >> $RES/logs/run_panels_reshade.out
echo done >> $RES/logs/run_panels_reshade.out
