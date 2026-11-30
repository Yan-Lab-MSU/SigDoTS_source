#!/bin/bash
# 28 Nov 2026: Visium HD Fig. 6 e with a |z-score| size legend (Guanao: "Keep A, add |z| legend"). One R process, one BLAS thread.
cd /home/guanao/Projects/spaSigClust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2
CORE=/home/guanao/Projects/spaSigClust/results/20260627_spaSigClustHC_VisiumHD_OV_v0.2.4_SpatialSHC_ROI_BANKSY_K=15/ov_visiumhd_results.rds
BV=/home/guanao/Projects/spaSigClust/results/20260627_v0.2.4_VisiumHD_OV_biological_verification
RES=/home/guanao/Projects/spaSigClust/results/20261128_v0.2.3.2_VisiumHD_OV_Fig6e_AbsZLegend
mkdir -p $RES/logs $RES/figure1
cp "$0" $RES/logs/
echo "start $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $RES/logs/run_fig6e.out
Rscript scripts/20261128_v0.2.3.2_VisiumHD_OV_MakeFigure1_PanelE_AbsZLegend.R --rds $CORE --bv-dir $BV --fig-dir $RES/figure1 --panel-i-only > $RES/logs/fig6e.log 2>&1
echo "fig6e exit $? $(date)" >> $RES/logs/run_fig6e.out
echo done >> $RES/logs/run_fig6e.out
