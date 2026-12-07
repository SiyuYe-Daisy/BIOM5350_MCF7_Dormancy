# Checks for this code delivery

- The original statistical-analysis script, configuration, workflow helpers, prioritization functions, and curated panel are byte-identical to the previously completed MCF7_Final_Report analysis.
- Run_MCF7_Project.R, the revised figure script, original analysis entry, and new supplementary export passed parsing in R 4.6.0 using WebR.
- The new base-R supplementary export was executed against the actual curation and DE tables. Its 29 rows and 26 columns match the previously delivered Table S1 exactly, including full-precision number strings, source URLs, all four contrast statuses, and row order. Duplicate-key, missing-key, and invalid filtered-value cases were rejected.
- The current result tables contain 26 genes × four contrasts: 100 tested entries and four filtered KDM4E entries. The panel has 29 gene–mark mappings because three genes map to both focus marks.
- Presentation changes update C/D labels and positions, use stars-only RNA heatmap cells, and pass explicit result paths so full mode uses its newly computed results. PCA variance percentages are exported from the current full run.
- The original delivery did not rerender the revised R figure. The plotting compatibility update below has now been executed successfully. DESeq2 was not rerun; original full-data validation is documented in analysis/VALIDATION.md. The Word report's embedded image uses slightly different typography from ggplot2; panel content, ordering, and data are preserved.

## Plotting compatibility update

- Reproduced the original script's exact failure with the included data: `Need 3 panels, but together nrow and ncol only provide 2.`
- Replaced implicit patchwork nesting with explicit `wrap_plots(list(...))` layouts, preserving all five panels and their ordering.
- PDF export now uses `grDevices::pdf` without Cairo. PNG export prefers ragg; macOS falls back to native Quartz when ragg is unavailable. Both PDFs are saved before PNG export.
- Executed the complete `Run_MCF7_Project.R` in `existing` mode using WebR R 4.6.0, ggplot2 4.0.3, patchwork 1.3.2, readxl 1.5.0.1, and ragg 1.5.2. The runner completed and generated both figures in PDF and PNG, Table S1, and run metadata in `outputs/existing/`.
- The five data CSVs produced before the original rendering failure are byte-identical to the corresponding files from the fixed run: main-figure plotted values, five-mark context, all-32 stage summaries, all-32 individual measurements, and histone overview provenance.
- All original analysis code, configuration, input data, curated mappings, and previously computed result tables remain byte-identical to the uploaded project. The fix changes plotting and export only; it does not refit models or recalculate FDR.
- Visually checked the main and supplementary PNGs for complete panels, readable labels, and clipping. Main PNG: 2800 by 2960 pixels; supplementary PNG: 2800 by 4000 pixels (400 dpi).
- The execution environment was not macOS. The ragg branch was tested; native macOS Quartz and the user's specific R 4.6.1 installation were not directly tested. Full mode was not rerun because the original Kallisto inputs are not included in this bundle.

The code uses installed package versions in the user's R environment. A prior run's session information and environment specification are included for reproducibility; the current runner records sessionInfo() for each execution.
