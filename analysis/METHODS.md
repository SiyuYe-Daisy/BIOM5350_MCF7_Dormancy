# Analysis methods: histone regulators during MCF7 dormancy

This analysis examines relationships between histone modifications and regulator RNA expression during MCF7 dormancy. Outputs include a curated writer/eraser table, sample QC and PCA, four differential-expression comparisons, RNA heatmaps, histone trajectories, and a candidate table that preserves both supporting and conflicting patterns. See the [project README](../README.md) for main findings and report-figure reproduction.

## Quick start

Keep the project folders together. Use Python 3.9 or later and R with the packages below. The usual route is the project-level runner, from the project root:

```bash
python3 analysis/scripts/prepare_inputs.py     # downloads ~100 MB; the Ensembl file can take 20-30 min
Rscript analysis/scripts/install_packages.R    # only if packages are not installed
Rscript Run_MCF7_Project.R full                # this analysis, then the report figure and Table S1
```

Input data are read from `~/P00_Final_Project_Data` when that folder exists (the course CoCalc data folder) and otherwise from `analysis/data/`; the downloader writes to the same place (see `scripts/data_location.R` and the README section *Data location*). The analysis script can also run on its own (`Rscript analysis/MCF7_epigenetic_analysis.R`, or open it in RStudio and click **Source** after preparing the inputs). Edit `config.R` if you want different input or output paths. Results are written to `analysis/results/`; rerunning overwrites results there. The main script resolves paths relative to its own location.

Alternatively, create the Conda environment with `conda env create -f analysis/environment.yml`, activate `mcf7-epigenetic`, and run the commands above. Package versions from each run are recorded in `results/provenance/sessionInfo.txt`.

## Project files

| File or folder | Purpose |
| --- | --- |
| `MCF7_epigenetic_analysis.R` | Readable, sequential analysis and plotting workflow |
| `config.R` | Paths, FDR cutoff, and count-filter settings |
| `scripts/data_location.R` | Chooses the data folder: `$MCF7_DATA_DIR`, `~/P00_Final_Project_Data`, or `analysis/data/` |
| `scripts/prepare_inputs.py` | Download public GEO, Ensembl 96, and Table 8 inputs; validate and record checksums |
| `scripts/workflow_helpers.R` | Input validation, transcript mapping, matrix handling, and histone transformations |
| `scripts/prioritize_candidates.R` | Documented descriptive evidence rules and candidate prioritization |
| `curation/histone_regulators.csv` | Prespecified, referenced gene-to-mark relationships |
| `curation/writers_sources.md`, `erasers_sources.md` | Primary evidence, biochemical limitations, and exclusions |
| `curation/EpiFactors_v2.1_source.csv` | Snapshot of the source database, with attribution below |
| `tests/` | Runnable checks of mapping, sample selection, histone handling, evidence rules, and saved outputs |
| `environment.yml` | Conda environment (R, DESeq2, tximport, plotting packages, Python) |
| `data/inputs/` | Selected metadata, exact transcript map, download manifest, and coverage checks |
| `results/tables/`, `results/figures/` | CSV tables and PDF/PNG figures |
| `results/models/`, `results/provenance/` | Fitted DESeq2 object and reproducibility records |

The repository omits large source sequences, Kallisto quantifications, `results/`, and the model object (see `../.gitignore`). The downloader retrieves public inputs; the R script generates analysis results and the fitted model. Small prepared metadata, the transcript map, and Table 8 are included here. A copy of the computed tables and provenance from the latest full run is kept in `../supplementary/` so that the report figure can be rebuilt without refitting DESeq2; report figures are in `../outputs/existing/`.

## Prespecified candidate panel

The panel contains **26 genes**, represented by 29 gene–mark relationships. Genes were curated before running differential expression. The table records the HGNC symbol, Ensembl ID, reviewed UniProt accession, role, measured mark, exact reaction, direct/indirect/context relationship, direction hypothesis, evidence scope, source links, and limitations.

EpiFactors v2.1 contains 24 of the 26 genes by UniProt accession. RAD23A/B were added from reviewed UniProt entries and a primary study; their single-study limitation is explicit. The table is a curated starting panel for review, not an exhaustive or independently validated mechanistic model.

Do not interpret every writer as increasing the measured mark or every eraser as decreasing it. For example, H3K9me2 can be both a substrate and a product; upstream H4K20me1 enzymes do not directly establish H4K20me3 levels. Ambiguous/indirect relationships retain `NA` direction. KDM1A/PHF2 contextual evidence and RAD23A/B's evidence limitations are retained. JMJD1C, UTY, and KDM4F are excluded for the reasons in the curation notes.

## Samples and RNA analysis

The analysis includes MCF7 estrogen deprivation only: three pretreatment/POT, two nominal day-30, two nominal day-60, and five awakening samples. The GEO source labels are preserved. Days 30/60 correspond to months 1/2; awakening has no shared fixed collection day. Of the 51 GEO samples, the others are excluded by a stated rule that `prepare_inputs.py` checks against the GEO metadata: tamoxifen and untreated arms (a different treatment question); terminal end-point (TEP) samples (not part of the awakening stage); estrogen-deprived latency samples at days 7 and 14 (the transition into dormancy rather than established dormancy); and estrogen-deprived dormancy at month 3 (day 90), because Supplementary Table 8 has no day-90 histone measurement to compare with.

The downloader uses the **complete Ensembl GRCh38.96 cDNA FASTA**, because the standard GTF omits alternative-reference transcripts present in the Kallisto files. All 188,753 exact versioned transcript IDs must match in all 12 files. EHMT2's canonical and six alternate MHC loci are grouped using their exact Ensembl 96 gene name; the mapping is exported. Other genes are not merged by approximate symbol or family membership. An optional `gene_panels.csv` can supply an explicit EHMT2 grouping instead.

`tximport` supplies estimated counts and gene-length information to DESeq2. The model is `~ group`. All genes with at least 10 estimated counts in at least two samples enter the model. BH correction uses the genome-wide retained, testable gene set **within each contrast**, before extracting the panel. Independent filtering is disabled to keep this testing set explicit. Automatic count replacement is disabled; unavailable statistics stay missing. Missing/low-count panel genes remain in outputs with a reason.

| Comparison | DESeq2 contrast weights: intercept, D30, D60, awakening |
| --- | --- |
| D30 vs POT | 0, 1, 0, 0 |
| D60 vs POT | 0, 0, 1, 0 |
| D60 vs D30 | 0, -1, 1, 0 |
| Awakening vs mean dormancy | 0, -0.5, -0.5, 1 |

The last contrast is an equally weighted average of dormant effects **on the log scale**, not a pooled dormant group. Reported fold changes are unshrunken. The default FDR threshold is 0.05; there is no additional arbitrary fold-change cutoff. Effect magnitudes are reported and used for descriptive ordering.

QC includes estimated fragment totals, detected genes, normalized count distributions, VST PCA, and sample distances. PCA uses the 500 most variable VST genes. Overlapping PCA labels are suppressed for readability; all sample coordinates and titles are exported. A sample is not automatically removed because it looks unusual. The RNA heatmap uses row-scaled `log2(TPM + 1)` for visualization only; TPM is never used as DESeq2 input. Grey heatmap rows indicate missing or undefined values.

## Histone analysis and candidate evidence

The analysis uses eight Table 8 samples (two per stage: POT.1/2, AI 30.1/2, AI 60.1/2, AI alpha/gamma), selecting H3K9me2, H3K27me3, and H4K20me3. Tamoxifen, AI day-7/14 latency, and TEP columns are not used, matching the RNA selection. Positive L/H ratios are log2-transformed and centered on each mark's mean pretreatment log2 ratio. Missing values remain missing. H3K27me3 has only one observed measurement at both D30 and D60. Stage means are connected for visual guidance; the samples are not tracked cell lineages and RNA/PTM samples are not treated as paired.

For each mark and each of the same four contrasts, the code computes a difference of stage mean log2 values and the minimum/maximum contrast over all combinations of observed values. **These ranges are not confidence intervals or significance tests.** A contrast has `replicated_separated` measurements only when every contributing stage has at least two values and the observed-combination range excludes zero. Otherwise it is labeled overlapping, limited-n, or missing-stage.

For an explicitly signed relationship, `sign(RNA log2FC) × reaction direction` is compared with the direction of the observed PTM mean contrast. This is a conditional screening hypothesis, because RNA does not measure enzyme activity.

The higher descriptive tier requires all of the following: a direct signed relationship with reviewed biochemical support, RNA FDR below the cutoff, and replicated-separated PTM measurements. Opposing directions qualify as well-supported **discordance**, not as evidence to discard. Lower-support agreement/disagreement is labeled descriptive; nonsignificant RNA is inconclusive. Unknown reaction directions are never forced to agree or conflict.

Candidates are sorted by number of higher-tier comparisons, number of directionally evaluable comparisons, minimum RNA FDR, maximum absolute RNA effect, maximum absolute PTM change, then gene/mark name. Concordance and discordance receive equal evidence weight. This is a transparent exploratory ordering, not a validated score of causality or enzyme dominance. The four contrasts reuse samples and their counts are not independent replications. Single-study or context restrictions in the source table still apply to every candidate, regardless of rank.

## Expected outputs

| Requested output | Key files under `results/` |
| --- | --- |
| Curated writer/eraser table | `tables/curated_histone_writer_eraser_table.csv` |
| Sample QC/PCA | `tables/sample_QC.csv`, `sample_PCA_coordinates.csv`; `figures/QC_*`, `sample_PCA.*` |
| Differential expression | Four `tables/genomewide_*.csv`; `regulator_differential_expression.csv` |
| RNA heatmaps and volcano plots | `figures/RNA_expression_heatmap.*`, `RNA_fold_change_heatmap.*`, `RNA_volcano_plots.*` |
| Histone trajectories | `figures/histone_modification_trajectories.*`; individual, stage-summary and descriptive-contrast tables |
| Candidate support/conflict | `tables/prioritized_candidate_regulators.csv`, `candidate_evidence_by_contrast.csv`, `candidate_summary_for_report.csv`; `figures/candidate_evidence_heatmap.*` |
| Combined display | `figures/combined_main_figure.pdf` and `.png` |

Use `candidate_summary_for_report.csv` for a concise summary and the full evidence table to inspect all comparisons, limitations, and references. The report's Figure 1 and Figure S1 are generated by the project-level `Run_MCF7_Project.R`; their output paths are documented in the [project README](../README.md).

## Tests and interpretation limits

```bash
cd analysis
Rscript tests/test_workflow.R
Rscript tests/test_prioritization.R
Rscript tests/test_outputs.R                   # audits a full run in results/
Rscript tests/test_outputs.R ../supplementary  # audits the precomputed tables used by existing mode
```

These tests cover gene mapping, sample selection, missing values, histone centering, contrast weights, eraser signs, conflicting evidence, small replicate counts, and unavailable results. Real-data execution and output checks are documented in `VALIDATION.md`.

Small sample sizes, treatment-duration/cell-state confounding, distinct RNA/PTM experiments, variable awakening times, and unmeasured protein/activity/cofactor changes limit interpretation. These outputs prioritize hypotheses for follow-up; they do not identify a dominant enzyme or establish causation.

## AI documentation and references

This code and curation were developed with ChatGPT/Codex assistance under the author's direction. The AI chat history and the AI-assisted implementation plan are in [`../AI_documentation/`](../AI_documentation/).

- [GEO GSE234171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234171)
- [Supplementary Table 8](https://aacr.figshare.com/articles/dataset/25729137)
- [Ensembl release 96 cDNA](https://ftp.ensembl.org/pub/release-96/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz)
- [tximport documentation](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html)
- [DESeq2 documentation](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [EpiFactors v2.1](https://epifactors.autosome.org/description), CC BY 4.0; Medvedeva et al., 2015, DOI:10.1093/database/bav067; Marakulina et al., 2022/2023, DOI:10.1093/nar/gkac989. Reaction-specific UniProt and primary references are in each curation row and the accompanying notes.
