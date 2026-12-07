# BIOM 5350: MCF7 histone regulator project

Open **Run_MCF7_Project.R** in RStudio and click **Source**. Keep the extracted folders together. The default `mode <- "existing"` uses the included RNA results and Table 8, so raw Kallisto files are not needed to recreate the report outputs.

## Run with existing results

Install `ggplot2`, `patchwork`, and `readxl` if they are missing:

```r
install.packages(c("ggplot2", "patchwork", "readxl"))
```

Then source `Run_MCF7_Project.R`, or run:

```bash
Rscript Run_MCF7_Project.R existing
```

### Plotting compatibility fix

The corrected `make_main_figure.R` builds each nested layout with an explicit
`wrap_plots(list(...))` grid. This fixes the previous `wrap_dims()` error about
three panels being placed in two cells, while preserving panels A through E.

PDF export now uses R's standard vector PDF device, which does not require
Cairo or XQuartz. PNG export uses `ragg` if installed, otherwise native Quartz
on macOS; supported non-macOS systems use their bitmap backend. If no supported
PNG device is available, install the optional package and rerun:

```r
install.packages("ragg")
```

To update an existing extracted project, replace its root `make_main_figure.R`
with the corrected file, close old plot devices with `graphics.off()`, and
source `Run_MCF7_Project.R` again with `mode <- "existing"`. No statistical
analysis, input values, comparisons, or FDR values were changed by this fix.

New files are written to `outputs/existing/`. They include the main figure as PDF and PNG, all-32 histone overview, contextual histone tables, plotted RNA values, and the complete Table S1 CSV. This mode uses existing genome-wide FDR values; it does not refit DESeq2. It does not regenerate the original QC or volcano plots, which require full mode.

## Rerun the complete RNA analysis

Change the runner's `mode` to `"full"`, or use the command below. Before doing so:

1. Check the paths in `analysis/config.R`. Small inputs, Table 8, the exact Ensembl 96 transcript map, and curation are included.
2. Supply the original Kallisto quantifications in `analysis/data/kallisto/`, or point `raw_tar` in the configuration to your downloaded `GSE234171_RAW.tar`.
3. Alternatively, download the public inputs with `python3 analysis/scripts/prepare_inputs.py` (Python 3.10 or later; standard library only). Large Kallisto inputs are not included in this ZIP.
4. Install any missing R packages with `Rscript analysis/scripts/install_packages.R`. Full mode requires `tximport`, `DESeq2`, `ggplot2`, `readxl`, `patchwork`, and `scales`.

```bash
Rscript Run_MCF7_Project.R full
```

The original complete analysis writes to the output directory in `analysis/config.R` (default `analysis/results/`). It produces sample QC/PCA, four genome-wide and panel DE tables, heatmaps, volcano plots, histone trajectories, candidate-evidence tables, the fitted DESeq2 model, and provenance. The runner then uses those newly computed tables to produce the main figure and Table S1 in `outputs/full/`. Rerunning either mode overwrites files in that mode's output directory.

## What to read or edit

| File | Purpose |
|---|---|
| `Run_MCF7_Project.R` | Entry point; select existing-results or full-analysis mode |
| `analysis/MCF7_epigenetic_analysis_revised.R` | Complete sequential RNA-seq, QC, histone, and prioritization analysis |
| `analysis/config.R` | Input paths and original statistical settings |
| `analysis/scripts/workflow_helpers.R` | Sample selection, annotation mapping, data validation, histone processing |
| `analysis/scripts/prioritize_candidates.R` | Descriptive supporting/conflicting-evidence rules |
| `make_main_figure.R` | Main report figure and 32-form histone overview |
| `scripts/export_supplementary_s1.R` | Join curation with all four DE contrasts, preserving missing/filtered results |
| `analysis/curation/` | Gene–mark relationships, source URLs, and evidence limitations |
| `supplementary/tables/` | Included results from the completed analysis, used by existing mode |
| `supplementary/provenance/` | Provenance from the completed analysis |

## Alignment with the revised report

- 26 unique genes, represented by 29 gene–mark relationships. H3K9me2 and H4K20me3 are the main focus; H3K27me3 regulators remain in supplementary results.
- Figure panels: A, PCA; B, five-mark histone context; C, individual H3K9me2/H4K20me3 measurements; D, H3K9me2 regulator RNA; E, H4K20me3 regulator RNA. C/D have been swapped to match the current report.
- RNA cells display significance stars, with nonsignificant results retained and filtered genes marked NA. Exact fold changes and FDR values are exported to CSV.
- The R figure regenerates the same data, panel content, and revised panel order. Its ggplot2 typography/spacing can differ from the image embedded in the Word draft.
- Table S1 contains gene/mark, role, specific reaction, relationship, evidence/limitations, source URLs, and log2FC/FDR/status for all four contrasts. Genes assigned to two marks appear twice but are counted once for panel-wide significance counts.
- RAD23A/B support a testable eraser hypothesis; no candidate is identified as a dominant regulator. The original prioritization retains conflicting and uncertain evidence.

## Analysis settings preserved

MCF7 estrogen-deprivation samples: 3 pretreatment, 2 D30, 2 D60, and 5 awakening. `tximport` imports Kallisto estimates and length information; DESeq2 uses `~ group`, counts ≥10 in ≥2 samples, genome-wide BH correction separately for each contrast, no independent filtering, no automatic count replacement, and unshrunken fold changes. Contrasts are D30/pretreatment, D60/pretreatment, D60/D30, and awakening minus the equally weighted dormant effects on the log scale.

Histone data are descriptive: positive L/H ratios are log2-transformed and centered on the pretreatment log2 mean. Missing measurements remain missing. The five-mark and all-32 heatmaps share a −3 to +3 scale; H3K27me3 has n=1 at D30 and D60. RNA and PTM measurements are compared by stage, not as matched samples.

## Checks and reproducibility

The original statistical-analysis script, helper functions, configuration, and curated inputs were copied without changes. Current additions are the runner, presentation updates to the figure, export of PCA variance metadata from each full run, and the joined Table S1 export. See `CODE_VALIDATION.md` for checks on this bundle; `analysis/VALIDATION.md` records the earlier full-data run.

Use `analysis/README.md` for detailed methods, source references, and interpretation limits. Retain your actual AI conversation history and AI-assisted implementation plan with the final submitted repository; they are not replaced by this code bundle.
