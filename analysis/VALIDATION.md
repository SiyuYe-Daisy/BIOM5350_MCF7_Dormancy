# Validation record

The full workflow was executed successfully on the public GSE234171 Kallisto files and the original Supplementary Table 8. All output figures and tables in this distribution were generated from those inputs. See `analysis_run.log`, `results/provenance/sessionInfo.txt`, and the input checksum/provenance files for the run record.

## Observed input and output counts

| Check | Actual result |
| --- | --- |
| RNA samples | 12: POT 3, D30 2, D60 2, awakening 5 |
| Exact versioned transcript matches | 188,753 of 188,753 in every sample |
| Imported gene rows after EHMT2 alternate-locus grouping | 40,314 |
| Retained genes in each genome-wide DE table | 19,309 |
| Curated genes / gene–mark relationships | 26 / 29 |
| Regulator DE rows | 104: 26 genes × four contrasts |
| Regulator contrast-evidence rows | 116: 29 relationships × four contrasts |
| Prioritized candidate rows | 29 |
| Panel genes with DE estimates | 25; KDM4E fails the count filter |
| Histone sample columns | Eight: two per stage |
| H3K27me3 missing observations | AI 30.1 and AI 60.1 remain missing |

The code successfully created all four genome-wide DE tables, QC/PCA plots, RNA heatmaps and volcano plots, histone trajectories, curated relationships, and the prioritized evidence tables. All figure types are provided as both PDF and PNG. The combined figure, evidence heatmap, PCA, and volcano plots were visually inspected.

## Checks performed

All three commands below completed successfully in native R:

```bash
Rscript tests/test_workflow.R
Rscript tests/test_prioritization.R
Rscript tests/test_outputs.R
```

- Input/helper checks cover the selected GEO accessions, invalid metadata, transcript versions, conflicting annotation, EHMT2 alternate-locus grouping, missing panel genes, and matrix dimensions.
- Histone tests use the actual workbook and independently verify log2 transformation, pretreatment centering, retained missing values, and per-stage observation counts.
- Synthetic evidence tests cover contrast weights, direct eraser signs, unknown/indirect relationships, discordance, nonsignificant or unavailable RNA statistics, and insufficient histone replication.
- The saved-output audit recalculates BH correction from all genome-wide P values in each contrast and checks every panel effect/statistic/FDR against its Ensembl-matched genome-wide row.
- The audit checks D60-versus-D30 fold changes against D60-versus-POT minus D30-versus-POT, and independently enumerates histone observation combinations to verify reported mean contrasts and descriptive ranges.
- Candidate sorting, supportive/conflicting comparison lists, and higher-tier evidence counts were checked. All 16 H3K27me3 evidence rows have `strong_directional_evidence = FALSE` because the relevant day-30/day-60 measurements have n = 1. H4K20me3 D60-versus-D30 remains `replicated_overlap`.
- KDM4E is retained as `filtered_low_counts`, with missing DE effects and FDR values in every contrast. Conflicting evidence is preserved in the candidate rankings.

The final PCA-only formatting adjustment removes text glyphs from its legend. It was regenerated from the saved fitted model; the output audit was repeated afterward. No fitted estimates were changed.

## Tested software

R 4.4.3; DESeq2 1.46.0; tximport 1.34.0; readxl 1.6.0; ggplot2 4.0.5; patchwork 1.3.2; scales 1.4.0. `environment.yml` describes the tested Conda environment. The public-input downloader uses Python's standard library and requires Python 3.10 or later.

## Scope of validation

Passing these checks verifies the implementation and internal consistency of the reported quantities. It does not validate biological causality, enzyme dominance, the independence of repeated contrasts, or statistical significance of the histone measurements. Literature restrictions and small sample sizes remain visible in the output tables.

`results/output_manifest.csv` records the complete local analysis run. The distribution intentionally omits the fitted model and large public source/raw files; use the preparation and analysis commands in `README.md` to recreate them. The fitted model's manifest entry therefore does not indicate a missing analysis step.
