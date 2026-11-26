# Figure scripts and assembly

There is one folder per main figure. The plotting scripts write panel PDFs at 7 pt text, each with a `_source` file holding the plotted data. The top-level README maps each panel to its analysis and figure script.

## How each figure was assembled

| Figure | Assembly |
| --- | --- |
| 1 | Assembled in Adobe Illustrator. Panel c is a schematic. Panels a and b show simulated data; the script for their final versions is to be added. |
| 2 | Panels a–d and i–m were arranged in Illustrator (`fig2.pdf`). `fig2/Fig2_v4_splitF.tex` (pdflatex) cuts those rows out of `fig2.pdf` as vector crops and adds panels e–h from the scripts here. `pdfcrop --margins 0` trims the result. |
| 3 | By code: `fig3/make_fig3_preview_v2.py` writes `fig3/Fig3_layout_preview_v2.tex`, and pdflatex builds the figure. |
| 4 | Panels arranged in Illustrator. |
| 5 | By code: `fig5/20261120_LiverAPAP_MainFigure_makeplot.R` draws and places every panel. |
| 6 | Panels arranged in Illustrator. |
| 7 | Panels arranged in Illustrator. |

## Changes made in Illustrator

[To complete and check before release.] The panel PDFs written by the scripts differ from the published figures in these ways:

- **Figure 2:** panel letters i–m were set by hand. The semisynthetic plotting script names its outputs Fig2j, Fig2k, Fig2l and Fig2mn.
- **Figure 4:**
  - label wording: "SpaSigClust" became "SigDoTS"; "Manual layer" became "Annotation"; "Oversegmentation" became "Candidate domains by BANKSY";
  - the y-axis title of panel f became "Module score";
  - the entropy values H_l and H_g in panel i were typed by hand.
- **Figure 6:**
  - panel titles were added;
  - candidate-domain labels were renamed (for example "BS 6" became "6"; "Group A (BS1)" became "Group A (cand. domain 1)");
  - "Enrichment" was added to the legends of d, i and k;
  - the adjusted p-value in panel h is shown as 1.000, where the script prints an uncapped 4.732;
  - the p-values in panel j (0.019, adjusted 0.222) were typed by hand.
- **Figure 7:** layout and label wording [to list].
