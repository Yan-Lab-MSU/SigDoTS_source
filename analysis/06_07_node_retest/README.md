# Node re-test with the replicate budget: Fig. 6 j and Fig. 7

Machine: Linux server.

In the June v0.2.4 runs, some deep nodes had too few valid null replicates to reach their significance threshold after hierarchical adjustment. These nodes were tested again with the v0.2.4 wrapper patched at run time with the replicate-budget rule of v0.2.5.2 (⌈1/α*⌉ − 1 valid null replicates; see Methods).

The re-tested nodes:
- ovarian Visium HD node 25 (domain D6);
- COAD Xenium ROI nodes 24 and 25, with their subtrees.

## Order

1. `20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R` (`_launch.sh`). It checks the md5 of the v0.2.4 wrapper and saves the patched engine and `subtree_v024.rds`.
2. `20261119_v0.2.5.2_FloorRerun_FigureInputs.R` puts the re-test decisions into the June result objects (`core_export/`) for the figure scripts.
