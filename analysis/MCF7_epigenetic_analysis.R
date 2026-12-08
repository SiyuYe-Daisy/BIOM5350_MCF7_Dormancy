# BIOM 5350: candidate regulators of histone modifications in MCF7 dormancy
# Normally run through ../Run_MCF7_Project.R (full mode). It can also run alone:
# RStudio: open this file and click Source; terminal: Rscript analysis/MCF7_epigenetic_analysis.R
# Edit config.R for paths/settings. See METHODS.md for data preparation and rules.

# 1. Locate the project and load dependencies ---------------------------------
script_frames <- sys.frames()
source_paths <- unlist(lapply(script_frames, function(x) x$ofile), use.names = FALSE)
cli_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script_path <- if (length(source_paths)) tail(source_paths, 1) else if (length(cli_path)) cli_path[1] else NA_character_
project_dir <- if (!is.na(script_path)) dirname(normalizePath(script_path)) else getwd()
source(file.path(project_dir, "config.R"))
source(file.path(project_dir, "scripts", "workflow_helpers.R"))
source(file.path(project_dir, "scripts", "prioritize_candidates.R"))

required <- c("tximport", "DESeq2", "ggplot2", "readxl", "patchwork", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "), ". See METHODS.md.")
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ggplot2)
  library(readxl)
  library(patchwork)
})
set.seed(5350)
group_order <- c("POT", "D30", "D60", "Awakening")
stage_colors <- c(POT = "#5C677D", D30 = "#CA8A04", D60 = "#C45338", Awakening = "#3C729F")
out <- config$output_dir
for (folder in c("tables", "figures", "models", "provenance")) {
  dir.create(file.path(out, folder), recursive = TRUE, showWarnings = FALSE)
}
write_table <- function(x, name) write.csv(x, file.path(out, "tables", paste0(name, ".csv")), row.names = FALSE, na = "")
save_plot <- function(p, name, width = 9, height = 5) {
  for (extension in c("pdf", "png")) {
    ggsave(file.path(out, "figures", paste0(name, ".", extension)), plot = p,
           width = width, height = height, units = "in", dpi = 300, bg = "white")
  }
}
theme_set(theme_minimal(base_size = 10))

# 2. Freeze the literature-curated panel BEFORE examining expression -----------
curation <- read.csv(config$curation_file, stringsAsFactors = FALSE, na.strings = c("", "NA"))
check_columns(curation, c("hgnc_symbol", "ensembl_gene_id", "role", "measured_mark",
                         "exact_reaction", "relationship", "direction", "evidence_class", "source_urls"), "Curation")
if (anyDuplicated(paste(curation$hgnc_symbol, curation$measured_mark))) stop("Duplicate curated gene/mark relationship.")
curation$included <- config$include_disputed | curation$evidence_class != "disputed"
write_table(curation, "curated_histone_writer_eraser_table")
candidate_map <- curation[curation$included, , drop = FALSE]
genes <- unique(candidate_map$hgnc_symbol)
gene_roles <- setNames(candidate_map$role[match(genes, candidate_map$hgnc_symbol)], genes)

# 3. Select samples, check annotation, and import Kallisto estimates ------------
samples <- read_samples(file.path(config$input_dir, "sample_metadata.csv"))
write_table(samples, "samples_used")
mapping <- prepare_mapping(file.path(config$input_dir, "transcript_to_gene_GRCh38_96.tsv.gz"),
                           candidate_map, file.path(config$input_dir, "gene_panels.csv"))
ids <- mapping$ids[genes]
write_table(mapping$panel, "gene_mapping_used")
write_table(mapping$alias_log, "EHMT2_annotation_grouping")
txi <- import_rna(samples, mapping$tx2gene, config$quant_dir, config$raw_tar)

# 4. Fit ALL genes passing the expression filter -------------------------------
# TPM is not a DESeq2 input. DESeqDataSetFromTximport uses count estimates and
# transcript-length offsets. Panel selection never defines the FDR universe.
keep <- rowSums(txi$counts >= config$min_count) >= config$min_samples
if (!any(keep)) stop("No genes pass the expression filter.")
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ group)
dds <- DESeq(dds[keep, ], minReplicatesForReplace = Inf)
expected <- c("Intercept", "group_D30_vs_POT", "group_D60_vs_POT", "group_Awakening_vs_POT")
if (!identical(resultsNames(dds), expected)) stop("Unexpected model coefficients.")
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)

# 5. Sample QC: totals, distribution, PCA, and sample distances -----------------
qc <- data.frame(sample = samples$geo_accession, title = samples$geo_title, group = samples$group,
                  estimated_fragments = colSums(txi$counts),
                  genes_detected = colSums(txi$counts > 0),
                  genes_at_least_10 = colSums(txi$counts >= 10),
                  imported_genes = nrow(txi$counts), retained_genes = nrow(dds),
                  missing_count_values = colSums(is.na(txi$counts)))
write_table(qc, "sample_QC")
p_totals <- ggplot(qc, aes(factor(title, levels = title), estimated_fragments / 1e6, fill = group)) +
  geom_col(width = 0.8) + scale_fill_manual(values = stage_colors) +
  labs(title = "Estimated fragment totals", x = NULL, y = "Estimated fragments (millions)") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "bottom")
save_plot(p_totals, "QC_fragment_totals")
distribution <- matrix_long(log2(counts(dds, normalized = TRUE) + 1), "log_count")
distribution$title <- factor(samples$geo_title[match(distribution$sample, samples$geo_accession)], levels = samples$geo_title)
distribution$group <- samples$group[match(distribution$sample, samples$geo_accession)]
p_distribution <- ggplot(distribution, aes(title, log_count, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) + scale_fill_manual(values = stage_colors) +
  labs(title = "Normalized count distributions", x = NULL, y = "log2(normalized count + 1)") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "bottom")
save_plot(p_distribution, "QC_count_distributions")
pca <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
variance <- round(100 * attr(pca, "percentVar"), 1)
pca$title <- samples$geo_title[match(pca$name, samples$geo_accession)]
write_table(pca, "sample_PCA_coordinates")
p_pca <- ggplot(pca, aes(PC1, PC2, color = group)) +
  geom_point(size = 3) + geom_text(aes(label = title), vjust = -0.7, size = 3, check_overlap = TRUE, show.legend = FALSE) +
  scale_color_manual(values = stage_colors) +
  labs(title = "Sample PCA", x = paste0("PC1 (", variance[1], "%)"), y = paste0("PC2 (", variance[2], "%)"),
       caption = "Top 500 variable genes after variance stabilization; groups are not removed.") +
  theme(legend.position = "bottom")
save_plot(p_pca, "sample_PCA", height = 6)
distances <- as.matrix(dist(t(assay(vsd))))
write.csv(distances, file.path(out, "tables", "sample_distances.csv"))
dist_long <- matrix_long(distances, "distance")
dist_long$gene <- factor(dist_long$gene, levels = rev(samples$geo_accession))
dist_long$sample <- factor(dist_long$sample, levels = samples$geo_accession)
p_distance <- ggplot(dist_long, aes(sample, gene, fill = distance)) + geom_tile() +
  scale_x_discrete(labels = setNames(samples$geo_title, samples$geo_accession)) +
  scale_y_discrete(labels = setNames(samples$geo_title, samples$geo_accession)) +
  scale_fill_gradient(low = "#F0F4F8", high = "#17324D") + coord_equal() +
  labs(title = "Sample distances", x = NULL, y = NULL, caption = "Euclidean distances across all retained variance-stabilized genes.") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())
save_plot(p_distance, "QC_sample_distances", height = 7)

# 6. Four prespecified comparisons, including change within dormancy -----------
# Awakening reference = equal-weight average of D30/D60 effects on the LOG scale.
comparisons <- list(D30_vs_POT = c(0, 1, 0, 0), D60_vs_POT = c(0, 0, 1, 0),
                     D60_vs_D30 = c(0, -1, 1, 0), Aw_vs_Dormancy = c(0, -0.5, -0.5, 1))
comparison_labels <- c(D30_vs_POT = "D30 vs POT", D60_vs_POT = "D60 vs POT",
                        D60_vs_D30 = "D60 vs D30", Aw_vs_Dormancy = "Aw vs mean dormancy")
genomewide <- lapply(names(comparisons), function(comparison) {
  all <- as.data.frame(results(dds, contrast = comparisons[[comparison]], alpha = config$fdr,
                               independentFiltering = FALSE, pAdjustMethod = "BH"))
  all$gene_id <- rownames(all)
  all$gene <- genes[match(all$gene_id, ids)]
  all$comparison <- comparison
  write_table(all, paste0("genomewide_", comparison))
  all
})
names(genomewide) <- names(comparisons)
de <- do.call(rbind, lapply(names(comparisons), function(comparison) {
  all <- genomewide[[comparison]]
  selected <- all[match(ids, all$gene_id), c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  status <- ifelse(!ids %in% rownames(txi$counts), "annotation_or_import_missing",
                    ifelse(!ids %in% rownames(dds), "filtered_low_counts",
                           ifelse(is.na(selected$pvalue), "pvalue_unavailable", "tested")))
  data.frame(gene = genes, gene_id = unname(ids), role = unname(gene_roles[genes]),
              comparison = comparison, status = unname(status), selected, row.names = NULL)
}))
write_table(de, "regulator_differential_expression")

# 7. RNA heatmaps and genome-wide volcano plots -------------------------------
tpm <- panel_matrix(txi$abundance, ids)
z <- t(scale(t(log2(tpm + 1)))); z[!is.finite(z)] <- NA_real_
write.csv(tpm, file.path(out, "tables", "regulator_TPM.csv"))
write.csv(z, file.path(out, "tables", "regulator_row_z_scores.csv"))
hm <- matrix_long(z, "z_score")
hm$gene <- factor(hm$gene, levels = rev(genes))
hm$sample <- factor(hm$sample, levels = samples$geo_accession)
hm$group <- samples$group[match(hm$sample, samples$geo_accession)]
p_rna <- ggplot(hm, aes(sample, gene, fill = z_score)) + geom_tile() +
  facet_grid(~group, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = setNames(samples$geo_title, samples$geo_accession)) +
  scale_fill_gradient2(low = "#E9C46A", mid = "white", high = "#583C87", midpoint = 0,
                       limits = c(-3, 3), oob = scales::squish, na.value = "grey80", name = "Row z") +
  labs(title = "Histone writer/eraser expression", x = NULL, y = NULL,
       caption = "Row-scaled log2(TPM + 1). Colors capped at +/-3; grey = unavailable/constant row.") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())
heatmap_height <- max(7, length(genes) * 0.23 + 2)
save_plot(p_rna, "RNA_expression_heatmap", height = heatmap_height)
de_plot <- de
de_plot$gene <- factor(de_plot$gene, levels = rev(genes))
de_plot$comparison <- factor(de_plot$comparison, levels = names(comparisons))
de_plot$label <- ifelse(is.na(de_plot$padj), "NA", ifelse(de_plot$padj < config$fdr, "*", ""))
p_fc <- ggplot(de_plot, aes(comparison, gene, fill = log2FoldChange)) +
  geom_tile(color = "white") + geom_text(aes(label = label), size = 3) +
  scale_x_discrete(labels = comparison_labels) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       na.value = "grey80", name = "log2FC") +
  labs(title = "Regulator differential expression", x = NULL, y = NULL,
       caption = paste0("* Genome-wide BH FDR < ", config$fdr, " per comparison. NA = no adjusted P value.\n",
                        "Unshrunken estimates; awakening uses an equal-weight dormant reference on the log scale.")) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p_fc, "RNA_fold_change_heatmap", width = 10, height = heatmap_height)
volcano <- do.call(rbind, genomewide)
volcano <- volcano[is.finite(volcano$log2FoldChange) & !is.na(volcano$padj), ]
volcano$comparison <- factor(volcano$comparison, levels = names(comparisons))
volcano$highlight <- ifelse(!is.na(volcano$gene), "Curated regulator", "Other gene")
volcano$neglog10 <- -log10(pmax(volcano$padj, .Machine$double.xmin))
p_volcano <- ggplot(volcano, aes(log2FoldChange, neglog10)) +
  geom_point(color = "grey75", size = 0.6, alpha = 0.5) +
  geom_point(data = volcano[volcano$highlight == "Curated regulator", ], color = "#8B2E5F", size = 1.7) +
  geom_hline(yintercept = -log10(config$fdr), linetype = 2, color = "grey45") +
  facet_wrap(~comparison, scales = "free", labeller = as_labeller(comparison_labels)) +
  labs(title = "Genome-wide expression changes", x = "log2 fold change", y = "-log10(BH-adjusted P)",
       caption = paste0("Purple points are the prespecified regulator panel; dashed line is FDR = ", config$fdr, "."))
save_plot(p_volcano, "RNA_volcano_plots", width = 11, height = 8)

# 8. Histone trajectories: individual observations and stage means -------------
# Stage is categorical. Awakening occurs at variable times, not day 90.
histone <- read_histones(config$histone_file)
histone_summary <- summarize_histones(histone)
write_table(histone, "histone_individual_measurements")
write_table(histone_summary, "histone_stage_summary")
histone_summary$group <- factor(histone_summary$group, levels = group_order)
histone_summary$mark <- factor(histone_summary$mark, levels = levels(histone$mark))
p_histone <- ggplot(histone, aes(group, change)) +
  geom_hline(yintercept = 0, color = "grey65", linetype = 2) +
  geom_line(data = histone_summary, aes(y = mean_change, group = mark), color = "#25364A", linewidth = 0.7) +
  geom_point(aes(color = group), position = position_jitter(width = 0.07, height = 0, seed = 5350),
              size = 2.5, na.rm = TRUE) +
  geom_point(data = histone_summary, aes(y = mean_change), shape = 95, size = 7) +
  geom_text(data = histone_summary, aes(y = Inf, label = paste0("n=", n)), vjust = 1.5, size = 3) +
  scale_color_manual(values = stage_colors) + facet_wrap(~mark, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.22))) +
  labs(title = "Histone modification trajectories", x = NULL, y = "log2(L/H) relative to pretreatment",
       caption = "Points = observations; line = stage means, not cell lineages. Descriptive only; panels have different scales.") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p_histone, "histone_modification_trajectories", width = 11, height = 5)

# 9. Integrate by stage; preserve support, conflict, and uncertain predictions --
# These are descriptive screening rules, not tests of enzyme activity/dominance.
priority <- prioritize_candidates(de, histone, candidate_map, fdr_cutoff = config$fdr)
write_table(priority$ptm_contrasts, "histone_contrasts_descriptive")
write_table(priority$evidence_by_contrast, "candidate_evidence_by_contrast")
write_table(priority$prioritized_candidates, "prioritized_candidate_regulators")
report_columns <- c("descriptive_rank", "hgnc_symbol", "measured_mark", "role", "relationship",
                     "priority_class", "direction_pattern", "strong_concordant_contrasts",
                     "strong_discordant_contrasts", "descriptive_only_contrasts", "rna_min_padj",
                     "rna_max_abs_log2FC", "ptm_min_stage_n", "notes")
write_table(priority$prioritized_candidates[, report_columns], "candidate_summary_for_report")

# A visual index of the evidence table. Lower-case labels are descriptive only.
evidence <- priority$evidence_by_contrast
evidence$candidate <- paste(evidence$hgnc_symbol, evidence$measured_mark, sep = " | ")
ranked_names <- with(priority$prioritized_candidates, paste(hgnc_symbol, measured_mark, sep = " | "))
evidence$candidate <- factor(evidence$candidate, levels = rev(ranked_names))
evidence$comparison <- factor(evidence$comparison, levels = names(comparisons))
evidence$display <- ifelse(evidence$direction_match == "concordant", "s",
                           ifelse(evidence$direction_match == "discordant", "c", "?"))
evidence$display[evidence$strong_directional_evidence] <- toupper(evidence$display[evidence$strong_directional_evidence])
p_evidence <- ggplot(evidence, aes(comparison, candidate, fill = display)) +
  geom_tile(color = "white") + geom_text(aes(label = display), size = 3) +
  scale_fill_manual(values = c(S = "#69B7AA", C = "#DB8E83", s = "#D2E8E2", c = "#F0DAD4", "?" = "#ECEFF3")) +
  scale_x_discrete(labels = comparison_labels) +
  labs(title = "Candidate RNA/histone pattern evidence", x = NULL, y = NULL,
       caption = paste0("S/s = concordant; C/c = discordant; ? = direction not evaluable.\n",
                        "Upper case: direct signed reaction, RNA FDR < ", config$fdr, ", >=2 PTM values/stage, separated observed ranges.\n",
                        "Lower case: descriptive only. These are screening rules, not causal tests; contrasts reuse samples.")) +
  theme(panel.grid = element_blank(), legend.position = "none", axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p_evidence, "candidate_evidence_heatmap", width = 11, height = max(8, length(ranked_names) * 0.23 + 3))

# 10. Save the combined display, model, and run provenance ----------------------
combined <- ((p_rna | p_fc) / p_histone) + plot_layout(heights = c(2.3, 1)) +
  plot_annotation(title = "Histone regulators across MCF7 dormancy and awakening",
                    subtitle = "Literature-curated panel; RNA and histone assays compared by stage")
save_plot(combined, "combined_main_figure", width = 17, height = heatmap_height + 5)
saveRDS(dds, file.path(out, "models", "DESeq2_model.rds"))
capture.output(sessionInfo(), file = file.path(out, "provenance", "sessionInfo.txt"))
dput(config, file = file.path(out, "provenance", "analysis_config.R"))
file.copy(config$curation_file, file.path(out, "provenance", "curation_snapshot.csv"), overwrite = TRUE)
input_paths <- c(file.path(config$input_dir, "sample_metadata.csv"),
                  file.path(config$input_dir, "transcript_to_gene_GRCh38_96.tsv.gz"),
                  config$histone_file, config$curation_file)
write.csv(data.frame(path = input_paths, md5 = unname(tools::md5sum(input_paths))),
           file.path(out, "provenance", "input_checksums.csv"), row.names = FALSE)
manifest <- list.files(out, recursive = TRUE, full.names = TRUE)
write.csv(data.frame(file = substring(manifest, nchar(out) + 2), bytes = file.info(manifest)$size),
           file.path(out, "output_manifest.csv"), row.names = FALSE)
message("Complete: ", length(genes), " genes; four RNA contrasts; results in ", out)
