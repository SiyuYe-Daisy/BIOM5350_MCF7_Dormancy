# Code and output validation

## Report figures and Table S1

`Run_MCF7_Project.R existing` completed using the included RNA tables and histone workbook. It generated the main figure and all-32-form overview as PDF and PNG, Table S1, plotting data, and run metadata in `outputs/existing/`.

The report-export run used WebR R 4.6.0, ggplot2 4.0.3, patchwork 1.3.2, readxl 1.5.0.1, and ragg 1.5.2. Its package versions are recorded in `outputs/existing/sessionInfo.txt`. The macOS Quartz branch was not directly tested.

## Verified output properties

- Table S1 has 29 gene-mark rows and 26 columns, including full-precision RNA statistics, all four contrast statuses, biochemical evidence, and source URLs.
- The regulator results contain 26 genes across four contrasts: 100 tested entries and four low-count-filtered KDM4E entries.
- Figure 1 displays 25 gene-mark relationships for 22 unique genes across four contrasts, giving 100 RNA heatmap cells. Repeated gene-mark rows are not independent tests.
- The histone overview retains all 32 peptide forms. Missing observations remain missing; H3K27me3 at D30/D60 and H3K36me2 at D60 are labeled n=1.
- Both PDFs contain one page. The main PNG is 2800 by 2960 pixels; the supplementary PNG is 2800 by 4000 pixels, each at 400 dpi. Both PNGs were visually checked for complete panels and readable labels.
- Supplementary export validation covers duplicate keys, missing keys, unavailable estimates, and preservation of numeric precision and source URLs.

## Full analysis and scope

The complete RNA analysis, input checks, and statistical-output checks are documented in [analysis/VALIDATION.md](analysis/VALIDATION.md). Its recorded environment is in `supplementary/provenance/sessionInfo.txt`.

Existing mode reads computed RNA statistics and does not refit DESeq2. Full mode requires the public Kallisto inputs and regenerates the analysis before exporting the report figures. These checks address reproducibility and numerical consistency; they do not establish biological causality or enzyme activity.
