#!/bin/bash
# 27 Nov 2026: COAD Xenium 12-domain figure panels (Guanao: "Yes, remake now"). One R process at a time, one BLAS thread.
cd /home/guanao/Projects/spaSigClust
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 R_LIBS=/home/guanao/R/x86_64-pc-linux-gnu-library/4.2
IN=/home/guanao/Projects/spaSigClust/results/20261125_v0.2.5.2_COADFigures_12Domains
CE=$IN/core_export
BV=$IN/biological_verification
RES=/home/guanao/Projects/spaSigClust/results/20261127_v0.2.5.2_COADFigures_12Domains_Panels
mkdir -p $RES/logs $RES/figures/figure2 $RES/figures/tree_sankey $RES/figures/merged_domains
echo "start $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $RES/logs/run_panels.out
Rscript scripts/20261127_v0.2.4_Xenium5K_COAD_MakeFigure_12Domains.R --rds $CE/coad_xenium5k_results.rds --bv-dir $BV --fig-dir $RES/figures/figure2 --panels C,G3B,G4,G5,H > $RES/logs/makefigure.log 2>&1
echo "makefigure exit $? $(date)" >> $RES/logs/run_panels.out
Rscript scripts/20261127_v0.2.4_Xenium5K_COAD_FigureI_expanded_refined_12Domains.R --gene-z-only > $RES/logs/figureI.log 2>&1
echo "figureI exit $? $(date)" >> $RES/logs/run_panels.out
Rscript scripts/20261127_v0.2.4_Xenium5K_COAD_HCtree_12Domains.R > $RES/logs/hctree.log 2>&1
echo "hctree exit $? $(date)" >> $RES/logs/run_panels.out
Rscript scripts/20261127_v0.2.4_Xenium5K_COAD_NegativeControl_MakeFigure_12Domains.R --rds $CE/coad_xenium5k_results.rds --core-dir $CE --bv-dir $BV --out-dir $RES/figures/merged_domains > $RES/logs/nc.log 2>&1
echo "nc exit $? $(date)" >> $RES/logs/run_panels.out
echo done >> $RES/logs/run_panels.out
