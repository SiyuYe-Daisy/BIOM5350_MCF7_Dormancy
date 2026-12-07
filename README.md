# Histone modifications and regulator expression during MCF7 dormancy

**Siyu Ye | BIOM 5350 Final Project**

**Report:** [Final write-up](Report/Siyu_Ye_BIOM5350_Writeup.pdf) | [Supplementary appendix](Report/Siyu_Ye_BIOM5350_Supplementary_Appendix.pdf)

## Research question

Do RNA expression changes in histone writers and erasers correspond to the accumulation of repressive histone marks during endocrine therapy-induced dormancy?

This project integrates bulk RNA-seq and histone mass-spectrometry measurements from the TRADITIOM study. It examines supporting, conflicting, and inconclusive RNA patterns across dormancy and awakening, using a curated panel of 26 regulator genes with 29 gene-mark relationships. H3K9me2 and H4K20me3 are the main focus; H3K27me3 regulators are included in supplementary results.

## Data sources and samples

- **RNA-seq:** [GEO GSE234171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234171), restricted to MCF7 estrogen-deprivation samples: 3 pretreatment, 2 day-30 (D30), 2 day-60 (D60), and 5 awakening samples. Tamoxifen, untreated, and terminal-endpoint samples are excluded.
- **Histone modifications:** [Supplementary Table 8](https://aacr.figshare.com/articles/dataset/25729137), using two selected MCF7 samples per stage. H3K27me3 has only one observed measurement at each dormant stage. RNA and histone samples are separate experiments and are not paired.
- **Annotation and curation:** Ensembl release 96 transcript-to-gene mapping, EpiFactors v2.1, reviewed UniProt entries, and primary studies. Reaction-specific sources and limitations are recorded in `analysis/curation/` and Table S1.
- **Source study:** Rosano et al. (2024), *Long-term Multimodal Recording Reveals Epigenetic Adaptation Routes in Dormant Breast Cancer Cells*. [DOI: 10.1158/2159-8290.CD-23-1161](https://doi.org/10.1158/2159-8290.CD-23-1161).

## Main findings

- **Lower RAD23A and RAD23B expression coincided with H4K20me3 accumulation during dormancy.** Both genes showed lower RNA expression at D30 and D60 than at pretreatment (FDR < 0.05 for each gene at both stages), while H4K20me3 increased 5.85-fold and 4.13-fold, respectively. Given the reported H4K20 demethylase activity of RAD23A and RAD23B, these results raise the possibility that reduced removal of the mark contributes to its accumulation in dormant MCF7 cells.
- **Histone accumulation is not accompanied by a uniform increase in writer RNA.** H3K9me2 and H4K20me3 increase at both D30 and D60, while their associated writers EHMT2 and KMT5C decrease significantly at both stages. Writer transcript abundance alone does not explain the observed mark changes.
- **The panel shows no significant RNA differences between the two dormant stages.** None of the 25 tested genes reaches FDR < 0.05 for D60 versus D30. This does not establish equivalence between stages, given the small sample sizes.
- **Awakening is associated with partial reversal of the focus marks.** Their stage means decrease from dormancy but remain above pretreatment. EHMT1 is nonsignificant in all four RNA contrasts; its expression does not support identifying it as a dominant regulator.

These results generate hypotheses about regulation. They do not measure enzyme activity or establish a causal or dominant regulator.

## Repository contents

| Path | Contents |
| --- | --- |
| [Report/](Report/) | Final write-up and supplementary appendix in PDF format |
| [AI_documentation/](AI_documentation/) | Project AI chat history and AI-assisted implementation plan |
| `Run_MCF7_Project.R` | Entry point for figure reproduction or the complete analysis |
| `make_main_figure.R` | Main figure and all-32-form histone overview |
| `scripts/export_supplementary_s1.R` | Combined regulator evidence and differential-expression table |
| `analysis/MCF7_epigenetic_analysis_revised.R` | RNA-seq, QC, histone, and candidate-evidence analysis |
| `analysis/config.R` | Input/output paths and analysis settings |
| `analysis/METHODS.md` | Detailed methods, curation rules, tests, and interpretation limits |
| `analysis/scripts/` | Data download, package installation, and analysis helpers |
| `analysis/data/` | Included small inputs, sample metadata, transcript mapping, and Table 8 |
| `analysis/curation/` | Gene-mark relationships, biochemical evidence, and references |
| `supplementary/tables/` | Computed RNA, histone, QC, and candidate-evidence tables |
| `supplementary/provenance/` | Input checksums, configuration, and environment records |
| `outputs/existing/` | Main figure, supplementary figure, Table S1, and plotting data |

## How to run

Keep the folder structure intact. Run terminal commands from the project root, where `Run_MCF7_Project.R` is located.

### Reproduce the report figures and Table S1

Install the plotting packages in R:

```r
install.packages(c("ggplot2", "patchwork", "readxl", "ragg"))
```

Then run in a terminal:

```bash
Rscript Run_MCF7_Project.R existing
```

Alternatively, open `Run_MCF7_Project.R` in RStudio, leave `mode <- "existing"`, and click **Source**. This mode uses the included RNA results and Table 8 to recreate the report outputs without refitting DESeq2.

### Run the complete analysis

Full analysis requires R with `tximport`, `DESeq2`, `ggplot2`, `readxl`, `patchwork`, and `scales`. The data downloader requires Python 3.10 or later and internet access.

```bash
python3 analysis/scripts/prepare_inputs.py
Rscript analysis/scripts/install_packages.R
Rscript Run_MCF7_Project.R full
```

Large Kallisto quantification files are not included in this repository. The downloader obtains the public inputs and records their sources and checksums. To reuse local inputs, set their paths in `analysis/config.R`.

Full mode writes analysis outputs to `analysis/results/` by default, then creates report outputs in `outputs/full/`. Each mode overwrites its own output files when rerun. Package versions are recorded in `sessionInfo.txt`.

## Results and output files

The paths below are relative to `outputs/existing/`. Full mode creates the corresponding report outputs under `outputs/full/`.

| Output | File |
| --- | --- |
| Figure 1: PCA, five-mark context, individual histone values, and regulator RNA heatmaps | `Main_Figure.pdf`, `Main_Figure.png` |
| Figure S1: all 32 reported peptide forms | `supplementary/figures/Histone_All32_Overview.pdf` and `.png` |
| Table S1: all 29 gene-mark relationships, evidence, and four RNA contrasts | `Supplementary_Table_S1_Regulator_Evidence_and_DE.csv` |
| RNA values displayed in Figure 1 | `Main_Figure_plotted_values.csv` |
| Histone context and complete measurements | `supplementary/tables/histone_five_mark_context.csv`, `histone_all32_stage_summary.csv`, `histone_all32_individual_measurements.csv` |

The root `supplementary/tables/` folder also contains four genome-wide differential-expression tables, sample QC, and complete regulator results. Full mode additionally generates QC plots, expression heatmaps, volcano plots, histone trajectories, candidate-evidence summaries, and a fitted DESeq2 model.

## Analysis summary

Kallisto estimates are imported with `tximport` and analyzed using DESeq2 with a `~ group` design. Genes must have at least 10 estimated counts in at least two samples. Fold changes are unshrunken; Benjamini-Hochberg adjustment is applied genome-wide within each contrast before extracting the regulator panel. Independent filtering and automatic count replacement are disabled. The four contrasts are D30 versus pretreatment, D60 versus pretreatment, D60 versus D30, and awakening versus the equal-weight mean D30/D60 effect on the log scale. PCA uses the 500 most variable variance-stabilized genes.

Histone values are log2(L/H) ratios centered on the mean pretreatment log2 ratio. Histone summaries are descriptive, with no statistical testing or imputation. The overview heatmaps share a -3 to +3 scale without row standardization. Nonsignificant RNA estimates remain visible, and filtered KDM4E estimates are shown as NA. Detailed methods, evidence rules, and limitations are described in [analysis/METHODS.md](analysis/METHODS.md).

## AI assistance

ChatGPT/Codex assisted with project planning, code development, figure preparation, and report writing. The project AI-use records are provided in [AI_documentation/](AI_documentation/):

- [AI Chat History](AI_documentation/AI%20Chat%20History.docx)
- [AI-assisted Implementation Plan](AI_documentation/AI-assisted%20Implementation%20Plan.docx)
