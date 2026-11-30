#!/bin/bash
# 28 Nov 2026 (v4: MPO for D8, panels e and f): COAD Fig. 7 panel e with horizontal lollipops (Guanao: "the domain labels are chaotic"). One R process, one BLAS thread.
cd /home/guanao/Projects/spaSigClust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2
IN=/home/guanao/Projects/spaSigClust/results/20261125_v0.2.5.2_COADFigures_12Domains
RES=/home/guanao/Projects/spaSigClust/results/20261128_v0.2.5.2_COADFigures_12Domains_PanelE
mkdir -p $RES/logs $RES/figures/figure2_v4
cp "$0" $RES/logs/
echo "start $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $RES/logs/run_panel_e_v4.out
Rscript scripts/20261128_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains_PanelE_v4.R --rds $IN/core_export/coad_xenium5k_results.rds --bv-dir $IN/biological_verification --fig-dir $RES/figures/figure2_v4 --panels G4,G5 > $RES/logs/makefigure_G4G5_v4.log 2>&1
echo "G4 exit $? $(date)" >> $RES/logs/run_panel_e_v4.out
echo done >> $RES/logs/run_panel_e_v4.out
