# MCF7 report figures from computed RNA results and histone measurements.
# Run: Rscript make_main_figure.R
# Optional: Rscript make_main_figure.R /path/to/results /path/to/figure_output /path/to/table8.xlsx
# Required input: a results folder containing the existing tables/ directory.
# All genes associated with the two selected marks are retained, regardless of FDR.

# 1. Locate files and load plotting/workbook packages ---------------------------
source_paths <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names = FALSE)
cli_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script_path <- if (length(source_paths)) tail(source_paths, 1) else if (length(cli_path)) cli_path[1] else NA_character_
project_dir <- if (!is.na(script_path)) dirname(normalizePath(script_path)) else getwd()
# The project runner passes explicit paths, so full mode uses the newly fitted
# results rather than the bundled reference tables. Direct CLI use is retained.
figure_paths <- getOption("mcf7.figure_paths", NULL)
args <- if (is.null(figure_paths)) commandArgs(trailingOnly = TRUE) else unlist(figure_paths, use.names = FALSE)
results_dir <- if (length(args) >= 1L) normalizePath(args[1], mustWork = TRUE) else file.path(project_dir, "supplementary")
figure_dir <- if (length(args) >= 2L) args[2] else project_dir
histone_file <- if (length(args) >= 3L) args[3] else file.path(project_dir, "analysis", "data", "histone", "table8.xlsx")
supplement_dir <- file.path(figure_dir, "supplementary")
for (folder in c("tables", "figures", "provenance")) dir.create(file.path(supplement_dir, folder), recursive = TRUE, showWarnings = FALSE)
for (package in c("ggplot2", "patchwork", "readxl")) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Install the R package: ", package)
}
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
read_result <- function(name) {
  path <- file.path(results_dir, "tables", paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing input: ", path)
  read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
}
pca <- read_result("sample_PCA_coordinates")
histone <- read_result("histone_individual_measurements")
histone_means <- read_result("histone_stage_summary")
de <- read_result("regulator_differential_expression")
curation <- read_result("curated_histone_writer_eraser_table")

# Display settings use genome-wide FDR values computed separately for each
# contrast in the differential-expression analysis.
marks <- c("H3K9me2", "H4K20me3")
stages <- c("POT", "D30", "D60", "Awakening")
stage_labels <- c(POT = "Pre", D30 = "D30", D60 = "D60", Awakening = "Aw")
stage_colors <- c(POT = "#596579", D30 = "#D49312", D60 = "#C45235", Awakening = "#3675A9")
stage_shapes <- c(POT = 15, D30 = 16, D60 = 17, Awakening = 18)
comparisons <- c("D30_vs_POT", "D60_vs_POT", "D60_vs_D30", "Aw_vs_Dormancy")
comparison_labels <- c("D30\nvs Pre", "D60\nvs Pre", "D60\nvs D30", "Aw vs\nDorm.")
fdr_cutoff <- 0.05
base_theme <- theme_minimal(base_size = 9, base_family = "sans") +
  theme(plot.title = element_text(size = 10, face = "bold", color = "#172B3A", margin = margin(b = 6)),
        plot.subtitle = element_text(size = 8, color = "#45515D"),
        panel.grid.minor = element_blank(), plot.margin = margin(6, 6, 6, 6),
        axis.title = element_text(size = 8), axis.text = element_text(size = 8, color = "#243746"),
        strip.text = element_text(size = 9, face = "bold"),
        legend.title = element_text(size = 8), legend.text = element_text(size = 8))
theme_set(base_theme)

# 2. Panel A: the existing PCA coordinates, with no jitter or sample removal ---
pca$group <- factor(pca$group, levels = stages)
stopifnot(nrow(pca) == 12L, !anyNA(pca$group), !anyDuplicated(pca$name))
# Optional saved variance metadata. If unavailable, use plain PC axis labels;
# never insert percentages from a different analysis.
axis_names <- c("PC1", "PC2")
variance_path <- file.path(results_dir, "tables", "sample_PCA_variance.csv")
if (file.exists(variance_path)) {
  variance <- read.csv(variance_path)
  percentages <- variance$variance_percent[match(axis_names, variance$component)]
  if (anyNA(percentages)) stop("Invalid PCA variance metadata.")
  axis_names <- sprintf("%s (%.1f%%)", axis_names, percentages)
}
p_pca <- ggplot(pca, aes(PC1, PC2, color = group, shape = group)) +
  geom_point(size = 2.8, alpha = 0.9) +
  scale_color_manual(values = stage_colors, labels = stage_labels, drop = FALSE) +
  scale_shape_manual(values = stage_shapes, labels = stage_labels, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = 0.15), breaks = c(-30, 0, 30)) +
  scale_y_continuous(expand = expansion(mult = 0.12)) +
  labs(title = "A  RNA sample QC", subtitle = "Top 500 variable genes",
       x = axis_names[1], y = axis_names[2], color = NULL, shape = NULL) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  theme(legend.position = "bottom", legend.key.width = grid::unit(0.25, "cm"),
        legend.spacing.x = grid::unit(0.06, "cm"), legend.margin = margin(0, 0, 0, 0),
        panel.grid.major = element_line(color = "#E8EDF0", linewidth = 0.3))

# 3. Panel C: keep every observed histone value; preserve missing values -------
h <- histone[histone$mark %in% marks, , drop = FALSE]
h$mark <- factor(h$mark, levels = marks)
h$group <- factor(h$group, levels = stages)
means <- histone_means[histone_means$mark %in% marks, , drop = FALSE]
means$mark <- factor(means$mark, levels = marks)
means$group <- factor(means$group, levels = stages)
stopifnot(nrow(h) == 16L, all(means$n == 2L), all(is.finite(h$change)))
# A small fixed horizontal offset reveals both observations even when equal.
# It changes no values. Lines connect stage means, not individual lineages.
h$x <- as.integer(h$group)
for (key in unique(paste(h$mark, h$group))) {
  rows <- which(paste(h$mark, h$group) == key)
  h$x[rows] <- h$x[rows] + seq(-0.08, 0.08, length.out = length(rows))
}
p_histone <- ggplot() +
  geom_hline(yintercept = 0, color = "#9DA9B0", linetype = "dashed", linewidth = 0.35) +
  geom_line(data = means, aes(as.integer(group), mean_change, group = mark),
            color = "#53626D", linewidth = 0.4) +
  geom_point(data = h, aes(x, change, fill = group), shape = 21, size = 2.3,
             stroke = 0.35, color = "#344651") +
  geom_segment(data = means, aes(x = as.integer(group) - 0.13, xend = as.integer(group) + 0.13,
                                 y = mean_change, yend = mean_change), color = "#172B3A", linewidth = 0.6) +
  facet_wrap(~ mark, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = stage_colors, guide = "none") +
  scale_x_continuous(breaks = 1:4, labels = stage_labels, limits = c(0.65, 4.35)) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.15))) +
  labs(title = "C  Individual histone values", subtitle = "n = 2 per stage; separate y-axis scales",
       x = NULL, y = "Change in log2(L/H)") +
  theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(color = "#E8EDF0", linewidth = 0.3),
        panel.spacing.x = grid::unit(0.35, "cm"), strip.background = element_rect(fill = "#EEF2F5", color = NA))


# 4. Panel B and supplement: Table 8 context, without new hypothesis tests -----
# Use the selected MCF7 samples and pretreatment-centered log2(L/H) values.
# Keep the 32 reported peptide forms, including unmodified/composite forms.
# H3K9ac|K14ac is a distinct worksheet row from H3K9acK14ac.
if (!file.exists(histone_file)) stop("Missing Table 8 workbook: ", histone_file)
sheets <- readxl::excel_sheets(histone_file)
sheet <- sheets[trimws(sheets) == "MCF7"]
if (length(sheet) != 1L) stop("Expected exactly one MCF7 worksheet.")
raw <- readxl::read_excel(histone_file, sheet = sheet, range = "A1:AH36",
                         col_names = FALSE, col_types = "text", .name_repair = "minimal")
peptide_names <- trimws(as.character(raw[[1]][5:36]))
headers <- trimws(as.character(unlist(raw[1, -1], use.names = FALSE)))
if (anyNA(peptide_names) || anyDuplicated(peptide_names) || length(peptide_names) != 32L) stop("Invalid peptide-form rows.")
histone_samples <- c("POT.1", "POT.2", "AI 30.1", "AI 30.2", "AI 60.1", "AI 60.2", "AI alpha", "AI gamma")
column_index <- match(histone_samples, headers) + 1L
if (anyNA(column_index)) stop("Selected histone sample missing from Table 8.")
mat <- vapply(column_index, function(j) {
  x <- trimws(as.character(raw[[j]][5:36]))
  absent <- is.na(x) | x == ""
  values <- suppressWarnings(as.numeric(x))
  if (any(!absent & (!is.finite(values) | values <= 0))) stop("Unexpected nonpositive or nonnumeric L/H ratio.")
  values[absent] <- NA_real_
  values
}, numeric(32))
dimnames(mat) <- list(peptide_names, histone_samples)
log_mat <- log2(mat)
if (anyNA(log_mat[, 1:2])) stop("Pretreatment measurements must be complete for this display.")
centered <- sweep(log_mat, 1L, rowMeans(log_mat[, 1:2, drop = FALSE]), "-")
all_individual <- as.data.frame(as.table(centered), stringsAsFactors = FALSE)
names(all_individual) <- c("mark", "sample", "change")
all_individual$LH_ratio <- as.vector(mat)
all_individual$log_LH <- as.vector(log_mat)
all_individual$group <- stages[ceiling(match(all_individual$sample, histone_samples) / 2)]
all_summary <- do.call(rbind, lapply(peptide_names, function(mark) {
  do.call(rbind, lapply(stages, function(stage) {
    x <- all_individual$change[all_individual$mark == mark & all_individual$group == stage]
    observed <- x[is.finite(x)]
    data.frame(mark = mark, group = stage, n = length(observed), missing_n = sum(!is.finite(x)),
               mean_change = if (length(observed)) mean(observed) else NA_real_,
               minimum = if (length(observed)) min(observed) else NA_real_,
               maximum = if (length(observed)) max(observed) else NA_real_)
  }))
}))
# Check that reading all forms reproduces every existing histone observation,
# including missing values. Existing CSV inputs are never overwritten.
old_index <- match(paste(histone$mark, histone$sample), paste(all_individual$mark, all_individual$sample))
stopifnot(!anyNA(old_index),
          isTRUE(all.equal(histone$change, all_individual$change[old_index], tolerance = 1e-12)))
context_marks <- c("H3K9me2", "H4K20me3", "H3K27me3", "H3K4me3", "H3K9ac|K14ac")
stopifnot(all(context_marks %in% peptide_names))
context <- all_summary[all_summary$mark %in% context_marks & all_summary$group != "POT", , drop = FALSE]
write.csv(all_individual, file.path(supplement_dir, "tables", "histone_all32_individual_measurements.csv"), row.names = FALSE, na = "")
write.csv(all_summary, file.path(supplement_dir, "tables", "histone_all32_stage_summary.csv"), row.names = FALSE, na = "")
write.csv(context, file.path(supplement_dir, "tables", "histone_five_mark_context.csv"), row.names = FALSE, na = "")
write.csv(data.frame(workbook = basename(histone_file), sheet = sheet, md5 = unname(tools::md5sum(histone_file)),
                     transformation = "mean(stage log2 L/H) - mean(pretreatment log2 L/H); no row scaling or tests"),
          file.path(supplement_dir, "provenance", "histone_overview_source.csv"), row.names = FALSE)

# The SAME fixed scale applies to all rows of BOTH histone overview figures.
# No row z-scoring and no clipped stage means; ±3 covers these selected data.
ptm_limit <- 3
if (any(abs(all_summary$mean_change) > ptm_limit, na.rm = TRUE)) stop("Expand ptm_limit to show every histone mean without clipping.")
# Axis labels only: Table 8 names such as "H3K9ac|K14ac" (K9ac or K14ac) stay
# unchanged in every table, but "|" is drawn as "/" because some sans-serif
# fonts render a vertical bar like the letter "l".
display_mark <- function(x) gsub("|", "/", x, fixed = TRUE)
make_histone_overview <- function(mark_order, title, subtitle, compact = FALSE) {
  dat <- all_summary[all_summary$mark %in% mark_order & all_summary$group != "POT", , drop = FALSE]
  dat$mark <- factor(dat$mark, levels = rev(mark_order))
  dat$group <- factor(dat$group, levels = stages[-1])
  number <- sprintf("%.2f", round(dat$mean_change, 2) + 0)
  dat$label <- ifelse(dat$n == 0, "NA\nn=0", paste0(number, ifelse(dat$n == 1, " (n=1)", "")))
  dat$text_color <- ifelse(abs(dat$mean_change) > 1.8, "white", "#172B3A")
  focus <- dat[as.character(dat$mark) %in% marks, , drop = FALSE]
  ggplot(dat, aes(group, mark, fill = mean_change)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_tile(data = focus, fill = NA, color = "#172B3A", linewidth = 0.65) +
    geom_text(aes(label = label, color = text_color), size = if (compact) 2.5 else 2.8,
              lineheight = 0.82, show.legend = FALSE) + scale_color_identity() +
    scale_x_discrete(labels = c("D30", "D60", "Aw"), position = "top", expand = c(0, 0)) +
    scale_y_discrete(labels = display_mark, expand = c(0, 0)) +
    scale_fill_gradient2(low = "#1B7837", mid = "#F7F7F7", high = "#762A83", midpoint = 0,
                         limits = c(-ptm_limit, ptm_limit), breaks = -3:3, na.value = "#D2D8DD",
                         name = "Histone mean change in log2(L/H)",
                         guide = guide_colorbar(direction = "horizontal", title.position = "top",
                                                barwidth = grid::unit(if (compact) 4.0 else 7.0, "cm"),
                                                barheight = grid::unit(0.2, "cm"))) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme(panel.grid = element_blank(), axis.text.y = element_text(size = if (compact) 8 else 9),
          axis.text.x.top = element_text(size = 8, margin = margin(b = 3)),
          legend.position = "bottom", legend.justification = "left",
          legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5),
          legend.margin = margin(3, 0, 0, 0), legend.box.spacing = grid::unit(0.05, "cm"),
          plot.margin = margin(6, 6, 3, 6))
}
p_overview <- make_histone_overview(context_marks, "B  Histone context", "Vs pretreatment; outlined rows = focus", compact = TRUE)
p_all32 <- make_histone_overview(peptide_names, "Supplementary Figure S1 | All 32 peptide forms",
                                "Selected MCF7 estrogen-deprivation samples; worksheet order retained") +
  labs(caption = paste("Values are mean log2(L/H) changes relative to pretreatment; no row z-scaling or statistical tests.",
                       "All cells have n = 2 except the three labeled n = 1 cells. Missing observations are not imputed.",
                       "Outlines identify H3K9me2 and H4K20me3. Unmodified and composite peptide forms are retained.", sep = "\n")) +
  theme(plot.caption = element_text(size = 8, hjust = 0), plot.title = element_text(size = 13, face = "bold"))

# 5. Join all curated gene/mark relationships to the existing DE estimates -----
selected <- curation[curation$measured_mark %in% marks & curation$included, , drop = FALSE]
stopifnot(!anyDuplicated(selected[c("hgnc_symbol", "measured_mark")]),
          !anyDuplicated(de[c("gene", "comparison")]))
plot_rows <- do.call(rbind, lapply(seq_len(nrow(selected)), function(i) {
  a <- selected[i, , drop = FALSE]
  b <- de[match(paste(a$hgnc_symbol, comparisons), paste(de$gene, de$comparison)), , drop = FALSE]
  if (anyNA(b$gene)) stop("Incomplete DE rows for ", a$hgnc_symbol)
  cbind(a[rep(1L, length(comparisons)), , drop = FALSE], b[, setdiff(names(b), "role"), drop = FALSE])
}))
rownames(plot_rows) <- NULL
stopifnot(nrow(plot_rows) == nrow(selected) * 4L)
plot_rows$comparison <- factor(plot_rows$comparison, levels = comparisons)
plot_rows$role <- factor(plot_rows$role, levels = c("writer", "eraser"), labels = c("Writers", "Erasers"))
plot_rows$significant <- !is.na(plot_rows$padj) & plot_rows$padj < fdr_cutoff
# Display significance stars; export exact fold changes and FDR values to CSV.
plot_rows$cell_text <- ifelse(is.na(plot_rows$log2FoldChange), "NA",
                            ifelse(plot_rows$significant, "*", ""))
# Mark important biochemical restrictions on the gene labels, not on the FDR.
# a: context/indirect; b: both produces and consumes H3K9me2;
# c: reported H4K20 demethylation relies on one primary study.
plot_rows$annotation_code <- ifelse(plot_rows$relationship %in% c("indirect", "context"), "a", "")
plot_rows$annotation_code[plot_rows$measured_mark == "H3K9me2" & grepl("^KDM4", plot_rows$gene)] <- "b"
plot_rows$annotation_code[plot_rows$measured_mark == "H4K20me3" & plot_rows$gene %in% c("RAD23A", "RAD23B")] <- "c"
plot_rows$display_gene <- ifelse(nzchar(plot_rows$annotation_code),
                               paste0(plot_rows$gene, " (", plot_rows$annotation_code, ")"), plot_rows$gene)
color_limit <- ceiling(max(abs(plot_rows$log2FoldChange), na.rm = TRUE) * 2) / 2
plot_rows$text_color <- ifelse(!is.na(plot_rows$log2FoldChange) & abs(plot_rows$log2FoldChange) > 0.6 * color_limit,
                              "white", "#172B3A")
write.csv(plot_rows, file.path(figure_dir, "Main_Figure_plotted_values.csv"), row.names = FALSE, na = "")

# 6. Panels D/E: one shared RNA scale, every contrast, and explicit NA cells ----
make_heatmap <- function(mark, title, show_legend = FALSE) {
  dat <- plot_rows[plot_rows$measured_mark == mark, , drop = FALSE]
  gene_order <- selected$hgnc_symbol[selected$measured_mark == mark]
  dat$gene <- factor(dat$gene, levels = rev(gene_order))
  labels <- setNames(dat$display_gene, as.character(dat$gene))
  ggplot(dat, aes(comparison, gene, fill = log2FoldChange)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = cell_text, color = text_color), size = 2.65, show.legend = FALSE) +
    scale_color_identity() +
    facet_grid(role ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_discrete(labels = comparison_labels, position = "top", expand = c(0, 0)) +
    scale_y_discrete(labels = labels, expand = c(0, 0)) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                         limits = c(-color_limit, color_limit), breaks = seq(-floor(color_limit), floor(color_limit)),
                         na.value = "#D2D8DD", name = "RNA log2 fold change",
                         guide = if (show_legend) guide_colorbar(direction = "horizontal", title.position = "top",
                                                                 barwidth = grid::unit(4.2, "cm"),
                                                                 barheight = grid::unit(0.25, "cm")) else "none") +
    labs(title = title, x = NULL, y = NULL) +
    theme(panel.grid = element_blank(), panel.spacing.y = grid::unit(0.18, "cm"),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 8, face = "bold"),
          strip.background = element_rect(fill = "#EEF2F5", color = NA),
          axis.text.y = element_text(size = 8.2, margin = margin(r = 3)),
          axis.text.x.top = element_text(size = 8, lineheight = 0.9, margin = margin(b = 5)),
          legend.position = "bottom", legend.justification = "left", legend.margin = margin(5, 0, 0, 0),
          plot.margin = margin(6, 7, 6, 4))
}
p_h3 <- make_heatmap("H3K9me2", "D  H3K9me2 regulators")
p_h4 <- make_heatmap("H4K20me3", "E  H4K20me3 regulators", show_legend = TRUE)

# 7. Compact page layout: the overview adds context without adding RNA genes --
# The longer H3K9 regulator panel occupies the right column. The individual
# histone measurements (C) and H4K20 regulator panel (E) share the left column.
# Explicit nested grids preserve the panel groups and their relative sizes.
# ggplotGrob() measures text on the active graphics device. When none is open,
# use an off-screen PDF device so Rscript does not leave an empty Rplots.pdf.
offscreen_device <- grDevices::dev.cur() == 1L
if (offscreen_device) grDevices::pdf(NULL)
top <- wrap_plots(list(wrap_elements(full = ggplotGrob(p_pca)),
                       wrap_elements(full = ggplotGrob(p_overview))),
                  nrow = 1, ncol = 2, widths = c(1, 1.18))
left <- wrap_plots(list(wrap_elements(full = ggplotGrob(p_histone)), p_h4),
                   nrow = 2, ncol = 1, heights = c(2.05, 3.35))
bottom <- wrap_plots(list(left, p_h3), nrow = 1, ncol = 2, widths = c(1, 1))
main_figure <- wrap_plots(list(top, bottom), nrow = 2, ncol = 1,
                          heights = c(2.8, 5.1)) +
  plot_annotation(title = "Histone context and regulator RNA in MCF7 dormancy",
                  caption = paste("RNA: * genome-wide BH FDR < 0.05; no star = threshold not met; grey NA = low counts.",
                                  "Pre = pretreatment; Aw = awakening; Dorm. = mean D30/D60 effect on the log scale.",
                                  "Gene labels: (a) indirect/context-dependent; (b) produces and consumes H3K9me2; (c) single-study annotation.", sep = "\n"),
                  theme = theme(plot.title = element_text(size = 12, face = "bold", color = "#172B3A"),
                                plot.caption = element_text(size = 7.1, hjust = 0, lineheight = 1.05, color = "#344651"),
                                plot.margin = margin(7, 7, 5, 7)))
if (offscreen_device) grDevices::dev.off()
# Export vector PDFs with the standard R PDF device.
save_pdf <- function(path, plot, width, height) {
  ggsave(path, plot = plot, device = grDevices::pdf, useDingbats = FALSE,
         width = width, height = height, units = "in", bg = "white", limitsize = FALSE)
}
save_png <- function(path, plot, width, height, dpi = 400) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    # Use ragg for PNG rendering when available.
    device <- function(filename, width, height, bg, ...) {
      ragg::agg_png(filename, width = width, height = height, units = "in",
                    res = dpi, background = bg, ...)
    }
  } else {
    # Choose an available platform-specific PNG device.
    png_type <- if (identical(Sys.info()[["sysname"]], "Darwin")) {
      if (!isTRUE(capabilities("aqua"))) {
        stop("This macOS R build has no Quartz support. Install ragg with install.packages('ragg') and rerun.",
             call. = FALSE)
      }
      "quartz"
    } else if (isTRUE(capabilities("cairo"))) {
      "cairo"
    } else if (.Platform$OS.type == "windows") {
      "windows"
    } else {
      stop("PNG export needs ragg on this system. Run install.packages('ragg') and rerun.",
           call. = FALSE)
    }
    device <- function(filename, width, height, bg, ...) {
      grDevices::png(filename, width = width, height = height, units = "in",
                     res = dpi, type = png_type, bg = bg, ...)
    }
  }
  ggsave(path, plot = plot, device = device, width = width, height = height,
         units = "in", dpi = dpi, bg = "white", limitsize = FALSE)
}
# Export both figures as vector PDF and 400 dpi PNG.
save_pdf(file.path(figure_dir, "Main_Figure.pdf"), main_figure, 7.0, 7.4)
save_pdf(file.path(supplement_dir, "figures", "Histone_All32_Overview.pdf"), p_all32, 7.0, 10.0)
save_png(file.path(figure_dir, "Main_Figure.png"), main_figure, 7.0, 7.4)
save_png(file.path(supplement_dir, "figures", "Histone_All32_Overview.png"), p_all32, 7.0, 10.0)
writeLines(c("Figure data and output checks: RNA estimates are read from the analysis tables.",
             paste("Displayed gene-mark relationships:", nrow(selected)),
             paste("Unique displayed genes:", length(unique(selected$hgnc_symbol))),
             paste("RNA heatmap cells:", nrow(plot_rows)),
             "All four comparisons and all associated curated genes are retained.",
             "Five-mark context and all 32 peptide forms use a shared +/-3 log2-change scale; no row scaling.",
             "n=1 labels: H3K27me3 at D30/D60 and H3K36me2 at D60; missing values preserved.",
             "No fitting, normalization, FDR recalculation, or significance-based gene selection was performed."),
           file.path(figure_dir, "Main_Figure_validation.txt"))
message("Created Main_Figure.pdf and Main_Figure.png in ", normalizePath(figure_dir))
