# Export the traceable regulator appendix from an existing analysis run.
# This file defines a function only: sourcing it does not run an analysis or
# write files. Run_MCF7_Project.R calls it in step 3. Standalone example, run
# from the project root after source("export_supplementary_s1.R"):
# export_supplementary_s1(
#   results_dir = "supplementary",
#   output_file = "outputs/existing/Supplementary_Table_S1_Regulator_Evidence_and_DE.csv"
# )
#
# No packages are required. The input tables, including genome-wide adjusted
# P values, are authoritative: this function does not refit DESeq2, recalculate
# FDR, round estimates, or infer a missing histone-effect direction.
export_supplementary_s1 <- function(results_dir, output_file) {
  if (!is.character(results_dir) || length(results_dir) != 1L ||
      is.na(results_dir) || !nzchar(results_dir)) {
    stop("results_dir must be one nonempty directory path.", call. = FALSE)
  }
  if (!is.character(output_file) || length(output_file) != 1L ||
      is.na(output_file) || !nzchar(output_file)) {
    stop("output_file must be one nonempty file path.", call. = FALSE)
  }

  table_dir <- file.path(path.expand(results_dir), "tables")
  curation_file <- file.path(table_dir, "curated_histone_writer_eraser_table.csv")
  de_file <- file.path(table_dir, "regulator_differential_expression.csv")
  missing_files <- c(curation_file, de_file)[!file.exists(c(curation_file, de_file))]
  if (length(missing_files)) {
    stop("Missing authoritative input table(s): ",
         paste(missing_files, collapse = "; "), call. = FALSE)
  }

  # Read numeric fields as text so every original digit survives the export.
  # Numeric conversion below is for validation only, never for writing values.
  read_preserving_values <- function(path) {
    read.csv(path, colClasses = "character", stringsAsFactors = FALSE,
             check.names = FALSE, na.strings = character(),
             fileEncoding = "UTF-8", comment.char = "")
  }
  require_columns <- function(x, required, label) {
    absent <- setdiff(required, names(x))
    if (length(absent)) {
      stop(label, " is missing column(s): ", paste(absent, collapse = ", "),
           call. = FALSE)
    }
    if (anyDuplicated(names(x))) {
      stop(label, " has duplicate column names.", call. = FALSE)
    }
    if (!nrow(x)) stop(label, " is empty.", call. = FALSE)
  }
  make_key <- function(gene, other) paste(gene, other, sep = "\r")
  blank <- function(x) is.na(x) | !nzchar(trimws(x)) | x == "NA"

  curated <- read_preserving_values(curation_file)
  de <- read_preserving_values(de_file)
  require_columns(curated, c(
    "hgnc_symbol", "ensembl_gene_id", "uniprot_accession", "measured_mark",
    "role", "relationship", "exact_reaction", "evidence_scope",
    "evidence_class", "notes", "source_urls", "direction", "direction_basis"
  ), "Curation table")
  require_columns(de, c("gene", "gene_id", "comparison", "status",
                         "log2FoldChange", "padj"), "Differential-expression table")

  if (any(blank(curated$hgnc_symbol) | blank(curated$measured_mark) |
          blank(curated$ensembl_gene_id)) ||
      any(blank(de$gene) | blank(de$comparison) | blank(de$status))) {
    stop("Gene, mark, gene ID, comparison, and status keys must be populated.",
         call. = FALSE)
  }
  curation_key <- make_key(curated$hgnc_symbol, curated$measured_mark)
  de_key <- make_key(de$gene, de$comparison)
  if (anyDuplicated(curation_key)) {
    stop("Curation contains duplicate gene-mark keys.", call. = FALSE)
  }
  if (anyDuplicated(de_key)) {
    stop("Differential-expression table contains duplicate gene-contrast keys.",
         call. = FALSE)
  }

  comparisons <- c("D30_vs_POT", "D60_vs_POT", "D60_vs_D30", "Aw_vs_Dormancy")
  genes <- unique(curated$hgnc_symbol)
  expected <- expand.grid(gene = genes, comparison = comparisons,
                          stringsAsFactors = FALSE)
  expected_key <- make_key(expected$gene, expected$comparison)
  if (length(setdiff(expected_key, de_key))) {
    missing <- expected[!expected_key %in% de_key, , drop = FALSE]
    stop("Missing expected gene-contrast rows: ",
         paste(paste(missing$gene, missing$comparison, sep = ": "),
               collapse = "; "), call. = FALSE)
  }
  if (length(setdiff(de_key, expected_key))) {
    stop("Differential-expression table contains genes or contrasts outside ",
         "the curated panel and its four expected comparisons.", call. = FALSE)
  }

  # One biological gene must have one canonical analysis ID even when its
  # annotation appears for more than one mark. EHMT2 alternate loci have already
  # been grouped upstream; they are not additional independent appendix genes.
  for (gene in genes) {
    ids <- unique(curated$ensembl_gene_id[curated$hgnc_symbol == gene])
    if (length(ids) != 1L || any(de$gene_id[de$gene == gene] != ids)) {
      stop("Conflicting canonical analysis IDs for ", gene, ".", call. = FALSE)
    }
  }

  for (field in c("log2FoldChange", "padj")) {
    present <- !blank(de[[field]])
    numeric_values <- suppressWarnings(as.numeric(de[[field]][present]))
    if (any(!is.finite(numeric_values))) {
      stop("Non-numeric or non-finite values in ", field, ".", call. = FALSE)
    }
    if (field == "padj" && any(numeric_values < 0 | numeric_values > 1)) {
      stop("FDR values must lie between zero and one.", call. = FALSE)
    }
  }
  tested <- de$status == "tested"
  filtered <- de$status == "filtered_low_counts"
  if (any(tested & (blank(de$log2FoldChange) | blank(de$padj)))) {
    stop("A tested row is missing its fold change or FDR.", call. = FALSE)
  }
  if (any(filtered & (!blank(de$log2FoldChange) | !blank(de$padj)))) {
    stop("Filtered genes must retain unavailable estimates, not numeric results.",
         call. = FALSE)
  }

  mark_order <- c("H3K9me2", "H4K20me3", "H3K27me3")
  figure_labels <- c(H3K9me2 = "Figure 1D", H4K20me3 = "Figure 1E",
                     H3K27me3 = "Supplementary only")
  if (any(!curated$measured_mark %in% mark_order) ||
      any(!curated$role %in% c("writer", "eraser"))) {
    stop("Unexpected mark or role; review appendix display labels before export.",
         call. = FALSE)
  }
  # Match the accompanying Word appendix: focus marks first, writers before
  # erasers, and contextual H3K9 erasers after the direct-reaction subset.
  # Additional curated genes, if any, follow these named genes without omission.
  display_gene_order <- c(
    "EHMT1", "EHMT2", "SETDB1", "SETDB2", "SUV39H1", "SUV39H2",
    "KDM3A", "KDM3B", "KDM4A", "KDM4B", "KDM4C", "KDM4D", "KDM4E",
    "KDM7A", "PHF8", "KDM1A", "PHF2", "KMT5A", "KMT5B", "KMT5C",
    "RAD23A", "RAD23B", "EZH1", "EZH2", "KDM6A", "KDM6B"
  )
  display_gene_order <- unique(c(display_gene_order, genes))
  ordering <- order(match(curated$measured_mark, mark_order),
                    match(curated$role, c("writer", "eraser")),
                    match(curated$hgnc_symbol, display_gene_order))
  curated <- curated[ordering, , drop = FALSE]

  # Preserve complete reactions, source URLs (including their original
  # delimiters), evidence limitations, and unsigned/unknown direction fields.
  out <- data.frame(
    gene = curated$hgnc_symbol,
    ensembl_gene_id = curated$ensembl_gene_id,
    uniprot_accession = curated$uniprot_accession,
    associated_histone_mark = curated$measured_mark,
    role = curated$role,
    figure_display = unname(figure_labels[curated$measured_mark]),
    relationship = curated$relationship,
    specific_reaction = curated$exact_reaction,
    evidence_scope = curated$evidence_scope,
    evidence_class = curated$evidence_class,
    evidence_limitations = curated$notes,
    supporting_sources = curated$source_urls,
    directional_hypothesis = curated$direction,
    direction_basis = curated$direction_basis,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  for (comparison in comparisons) {
    index <- match(make_key(out$gene, comparison), de_key)
    # The key check above makes a failed join an error, rather than silently
    # converting missing rows into apparently nonsignificant results.
    if (anyNA(index)) stop("Internal error: incomplete gene-contrast join.")
    out[[paste0(comparison, "_log2FC")]] <- de$log2FoldChange[index]
    out[[paste0(comparison, "_FDR")]] <- de$padj[index]
    out[[paste0(comparison, "_status")]] <- de$status[index]
  }
  rownames(out) <- NULL

  output_file <- path.expand(output_file)
  if (!dir.exists(dirname(output_file)) &&
      !dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create output directory: ", dirname(output_file),
         call. = FALSE)
  }
  write.csv(out, output_file, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  message("Exported ", nrow(out), " gene-mark rows for ",
          length(unique(out$gene)), " genes; ", nrow(de),
          " gene-contrast entries (", sum(tested), " tested, ",
          sum(filtered), " filtered_low_counts).")
  invisible(out)
}
