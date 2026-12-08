# Code and output validation

## Report figures and Table S1

`Rscript Run_MCF7_Project.R existing` completed using the precomputed RNA tables in `supplementary/` and the Table 8 workbook. It generated the main figure and the all-32-form histone overview as PDF and PNG, Table S1, the plotted values, and run metadata in `outputs/existing/`. The run used R 4.6.1 on macOS with ggplot2 4.0.3, patchwork 1.3.2, readxl 1.5.0, and ragg 1.5.2 for PNG output; package versions are recorded in `outputs/existing/sessionInfo.txt`.

`Rscript Run_MCF7_Project.R full` was run from the same repository after `analysis/scripts/prepare_inputs.py` downloaded the public inputs. Its Figure 1, Table S1, and plotted values matched the existing-mode outputs, so the report figure can be rebuilt either from the precomputed tables or from the raw GEO files.

## Verified output properties

- Table S1 has 29 gene-mark rows and 26 columns, including full-precision RNA statistics, all four contrast statuses, biochemical evidence, and source URLs.
- The regulator results contain 26 genes across four contrasts: 100 tested entries and four low-count-filtered KDM4E entries.
- Figure 1 displays 25 gene-mark relationships for 22 unique genes across four contrasts, giving 100 RNA heatmap cells. Repeated gene-mark rows are not independent tests.
- The histone overview retains all 32 peptide forms. Missing observations remain missing; H3K27me3 at D30/D60 and H3K36me2 at D60 are labeled n=1.
- Both PDFs contain one page. The main PNG is 2800 by 2960 pixels; the supplementary PNG is 2800 by 4000 pixels, each at 400 dpi. Both PNGs were visually checked for complete panels and readable labels.
- Supplementary export validation covers duplicate keys, missing keys, unavailable estimates, and preservation of numeric precision and source URLs.

## Full analysis and scope

The complete RNA analysis, input checks, and statistical-output checks are documented in [analysis/VALIDATION.md](analysis/VALIDATION.md). Its recorded environment and input checksums are in `supplementary/provenance/`.

Existing mode reads computed RNA statistics and does not refit DESeq2. Full mode requires the public Kallisto inputs and regenerates the analysis before exporting the report figures. These checks address reproducibility and numerical consistency; they do not establish biological causality or enzyme activity.
