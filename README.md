# Histone modifications and regulator expression during MCF7 dormancy

**Siyu Ye | BIOM 5350 Final Project**

**Report:** [Final write-up](Report/Siyu_Ye_BIOM5350_Writeup.pdf) | [Supplementary appendix](Report/Siyu_Ye_BIOM5350_Supplementary_Appendix.pdf)

## Research question

Do RNA expression changes in histone writers and erasers correspond to the accumulation of repressive histone marks during endocrine therapy-induced dormancy?

This project integrates bulk RNA-seq and histone mass-spectrometry measurements from the TRADITIOM study. It examines supporting, conflicting, and inconclusive RNA patterns across dormancy and awakening, using a curated panel of 26 regulator genes with 29 gene-mark relationships. H3K9me2 and H4K20me3 are the main focus; H3K27me3 regulators are included in supplementary results.

## Data sources and samples

- **RNA-seq:** [GEO GSE234171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234171) Kallisto abundance files. Of the 51 GEO samples, 12 MCF7 samples are used: 3 pretreatment, 2 day-30 (D30), 2 day-60 (D60), and 5 awakening samples under estrogen deprivation.
- **Excluded samples (and why):** tamoxifen and untreated arms (a different treatment question); terminal end-point (TEP) samples (not part of the awakening stage); estrogen-deprived latency samples at days 7 and 14 (the transition into dormancy, not established dormancy); and estrogen-deprived dormancy at month 3 (day 90), because Supplementary Table 8 has no day-90 histone measurement to compare with. `analysis/scripts/prepare_inputs.py` checks that the 12 accessions are exactly the samples that meet this rule in the GEO metadata.
- **Histone modifications:** [Supplementary Table 8](https://aacr.figshare.com/articles/dataset/25729137), using two MCF7 samples per stage (POT.1/2, AI 30.1/2, AI 60.1/2, AI alpha/gamma). H3K27me3 has only one observed measurement at each dormant stage. RNA and histone samples are separate experiments and are not paired.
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
| [`Report/`](Report/) | Final write-up and supplementary appendix (PDF) |
| [`AI_documentation/`](AI_documentation/) | AI chat history and AI-assisted implementation plan |
| `Run_MCF7_Project.R` | **Entry point.** `existing` mode rebuilds the report figure and Table S1; `full` mode reruns the whole analysis first |
| `make_main_figure.R` | Figure 1 and Supplementary Figure S1 (all 32 histone peptide forms); called by the entry point |
| `export_supplementary_s1.R` | Builds Table S1 (regulator evidence plus all four RNA contrasts); called by the entry point |
| `analysis/MCF7_epigenetic_analysis.R` | Full RNA-seq analysis: import, QC/PCA, DESeq2, histone summaries, candidate evidence |
| `analysis/config.R` | Input/output paths, FDR cutoff, and count-filter settings |
| `analysis/scripts/prepare_inputs.py` | Downloads GEO, Ensembl 96, and Table 8 inputs; checks the sample rule; records checksums |
| `analysis/scripts/install_packages.R` | Installs missing R packages (CRAN and Bioconductor) |
| `analysis/scripts/data_location.R` | Finds the data folder (`~/P00_Final_Project_Data` or `analysis/data/`) |
| `analysis/scripts/workflow_helpers.R`, `prioritize_candidates.R` | Helper functions and the documented evidence rules |
| `analysis/tests/` | Three test scripts (see [Tests](#tests)) |
| `analysis/environment.yml` | Optional Conda environment |
| `analysis/data/` | Small inputs kept in the repository: sample metadata, transcript map, download manifest, Table 8 (see [Data location](#data-location)) |
| `analysis/curation/` | Gene-mark relationships, biochemical evidence, and references |
| `analysis/METHODS.md`, `analysis/VALIDATION.md` | Detailed methods and the record of the full-analysis run and checks |
| `supplementary/tables/`, `supplementary/provenance/` | Precomputed results of the latest full run (genome-wide DE tables, QC, PCA, histone and candidate tables) with input checksums and `sessionInfo`. Existing mode reads these instead of refitting DESeq2 |
| `outputs/existing/` | Report outputs: Figure 1, Figure S1, Table S1, plotted values, and run details |
| `CODE_VALIDATION.md` | Record of the report-figure run and output checks |
| `bundle_checksums.csv` | SHA-256 checksums of every file in the repository, to confirm a download is complete |
| `.gitignore` | Keeps large downloads and regenerated full-mode folders out of the repository |

## Display item of merit

**Figure 1 of the write-up is written to `outputs/existing/Main_Figure.png`** (and `Main_Figure.pdf`) by `Rscript Run_MCF7_Project.R existing`. Full mode writes the same figure to `outputs/full/Main_Figure.png`. The numbers drawn in it are saved in `Main_Figure_plotted_values.csv` in the same folder.

## Data location

The code reads its input data from **`~/P00_Final_Project_Data`** when that folder exists (the course data folder on CoCalc), and otherwise from `analysis/data/` in this repository. A different folder can be chosen with the `MCF7_DATA_DIR` environment variable. Inside the data folder the layout is:

```
P00_Final_Project_Data/
  kallisto/   12 GEO Kallisto files, GSM*_R*.abundance.tsv.gz   (full mode)
  inputs/     sample_metadata.csv, transcript_to_gene_GRCh38_96.tsv.gz, download records
  histone/    table8.xlsx  (Supplementary Table 8)
  sources/    GEO SOFT file and Ensembl 96 cDNA FASTA (used only by the downloader)
```

Any item missing from the data folder is taken from the repository copy, and the repository already contains `inputs/` and `histone/table8.xlsx`. The report figure therefore needs no external data; only full mode needs the Kallisto files. The search order is implemented once in `analysis/scripts/data_location.R` (R) and mirrored in `prepare_inputs.py`.

## How to run

### On CoCalc (as the graders will run it)

```bash
cd ~
git clone https://github.com/SiyuYe-Daisy/BIOM5350_MCF7_Dormancy.git
cd BIOM5350_MCF7_Dormancy
Rscript -e 'install.packages(c("ggplot2", "patchwork", "readxl", "ragg"), repos = "https://cloud.r-project.org")'  # if missing
Rscript Run_MCF7_Project.R existing        # Figure 1 -> outputs/existing/Main_Figure.png
```

For the complete analysis on CoCalc, the Kallisto files are already in `~/P00_Final_Project_Data/kallisto/`, so no download is needed:

```bash
Rscript analysis/scripts/install_packages.R   # only if DESeq2/tximport are missing
Rscript Run_MCF7_Project.R full               # Figure 1 -> outputs/full/Main_Figure.png
```

The first line of the run log reports which data folder was used.

### Anywhere else

Run all commands from the project root (the folder containing `Run_MCF7_Project.R`). Report figure and Table S1 (about 1 minute):

```bash
Rscript -e 'install.packages(c("ggplot2", "patchwork", "readxl", "ragg"), repos = "https://cloud.r-project.org")'  # if missing
Rscript Run_MCF7_Project.R existing
```

Alternatively, open `Run_MCF7_Project.R` in RStudio, leave `mode <- "existing"`, and click **Source**. This mode reads the precomputed RNA tables in `supplementary/`, recomputes all histone values directly from Table 8, and writes to `outputs/existing/`.

Complete analysis (Python 3.9 or later with the standard library only, internet access, and R with `tximport`, `DESeq2`, `ggplot2`, `readxl`, `patchwork`, `scales`, and `ragg`):

```bash
python3 analysis/scripts/prepare_inputs.py   # downloads into the data folder described above
Rscript analysis/scripts/install_packages.R
Rscript Run_MCF7_Project.R full
```

The downloader fetches about 100 MB. The 69 MB Ensembl 96 cDNA file is served slowly and can take 20-30 minutes; an interrupted download can be restarted and finished files are reused. Once inputs are present, package installation and the R analysis take under a minute with binary packages. Full mode writes analysis outputs to `analysis/results/` and report outputs to `outputs/full/`; both folders are regenerated on every run and are git-ignored.

### Tests

```bash
cd analysis
Rscript tests/test_workflow.R                  # mapping, sample selection, histone handling
Rscript tests/test_prioritization.R            # contrast weights and evidence rules
Rscript tests/test_outputs.R                   # audits a full run in analysis/results/
Rscript tests/test_outputs.R ../supplementary  # audits the precomputed tables
```

## Results and output files

The paths below are relative to `outputs/existing/`. Full mode creates the same files under `outputs/full/`.

| Output | File |
| --- | --- |
| Figure 1: PCA, five-mark context, individual histone values, and regulator RNA heatmaps | `Main_Figure.pdf`, `Main_Figure.png` |
| Figure S1: all 32 reported peptide forms | `supplementary/figures/Histone_All32_Overview.pdf` and `.png` |
| Table S1: all 29 gene-mark relationships, evidence, and four RNA contrasts | `Supplementary_Table_S1_Regulator_Evidence_and_DE.csv` |
| RNA values displayed in Figure 1 | `Main_Figure_plotted_values.csv` |
| Histone context and complete measurements | `supplementary/tables/histone_five_mark_context.csv`, `histone_all32_stage_summary.csv`, `histone_all32_individual_measurements.csv` |
| Run record | `sessionInfo.txt`, `run_details.txt`, `Main_Figure_validation.txt` |

Full mode additionally generates QC plots, expression heatmaps, volcano plots, histone trajectories, candidate-evidence summaries, and a fitted DESeq2 model in `analysis/results/`.

## Analysis summary

Kallisto estimates are imported with `tximport` and analyzed using DESeq2 with a `~ group` design. Genes must have at least 10 estimated counts in at least two samples (19,309 genes retained). Fold changes are unshrunken; Benjamini-Hochberg adjustment is applied genome-wide within each contrast before extracting the regulator panel. Independent filtering and automatic count replacement are disabled. The four contrasts are D30 versus pretreatment, D60 versus pretreatment, D60 versus D30, and awakening versus the equal-weight mean D30/D60 effect on the log scale. PCA uses the 500 most variable variance-stabilized genes.

Histone values are log2(L/H) ratios centered on the mean pretreatment log2 ratio. Histone summaries are descriptive, with no statistical testing or imputation. The overview heatmaps share a -3 to +3 scale without row standardization. Nonsignificant RNA estimates remain visible, and filtered KDM4E estimates are shown as NA. In figure labels, Table 8 names such as `H3K9ac|K14ac` are drawn as `H3K9ac/K14ac` so the bar is not mistaken for the letter "l"; tables use the Table 8 names. Detailed methods, evidence rules, and limitations are described in [analysis/METHODS.md](analysis/METHODS.md).

## AI assistance

ChatGPT/Codex assisted with project planning, code development, figure preparation, and editing. The AI-use records are in [AI_documentation/](AI_documentation/):

- [AI Chat History](AI_documentation/AI_Chat_History.docx)
- [AI-assisted Implementation Plan](AI_documentation/AI-assisted%20Implementation%20Plan.docx)
