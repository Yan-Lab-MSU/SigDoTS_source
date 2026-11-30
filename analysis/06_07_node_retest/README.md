# Node re-test with the replicate budget: Fig. 6 j and Fig. 7

Machine: Linux server.

In the June v0.2.4 runs, some deep nodes had too few valid null replicates to reach their significance threshold after hierarchical adjustment. These nodes were tested again with the v0.2.4 wrapper patched at run time with the replicate-budget rule of v0.2.5.2 (⌈1/α*⌉ − 1 valid null replicates; see Methods).

The re-tested nodes:
- ovarian Visium HD node 25 (domain D6);
- COAD Xenium ROI nodes 24 and 25, with their subtrees;
- COAD Xenium ROI nodes 22 and 23, with their subtrees. These used the same engine, settings and seeds as nodes 24 and 25, and an attempt cap of 10 × B null draws per node (Methods: up to 9B_v additional draws), because most null draws at these nodes had no testable split.

## Order

1. `20261119_v0.2.5.2_RealData_FloorRerun_ValidBudget.R` (`_launch.sh`). It checks the md5 of the v0.2.4 wrapper and saves the patched engine (`engine_v0.2.4_wrapper_validbudget.R`) and `subtree_v024.rds`.
2. `20261119_v0.2.5.2_FloorRerun_FigureInputs.R` puts the re-test decisions into the June result objects (`core_export/`) for the figure scripts. Fig. 6 j uses this output.
3. `20261125_v0.2.5.2_COAD_Nodes22_23_AttemptCap.R` (`_launch.sh`; modes `dryrun`, `subtree`). It reads the engine and `subtree_v024.rds` from step 1, checks that the engine is unchanged, and tests nodes 22 and 23 top-down. Results: node 22 (candidate 1 vs 2 + 13), p = 1/209; node 19 (2 vs 13), p = 1/265; node 23 (10 vs 6 + 8), p = 1/269. All three are rejected. Node 21 (6 vs 8) is not tested, because candidate 6 has 52 cells, below the minimum child size of 100.
4. `20261125_v0.2.5.2_COAD12_FigureInputs.R` writes the COAD result object with the decisions of steps 1 and 3 (12 domains: D1–D6 and D9 as before; D7 = candidate 2, D8 = candidates 6 + 8, D10 = 1, D11 = 13, D12 = 10) to `core_export/`. Fig. 7 and Supplementary Figs. S19 and S20 use this output.
