# Input checks and transformations used by the main analysis.
# Functions here do not infer gene function from observed expression.

check_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "))
}

read_samples <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE)
  check_columns(x, c("stage", "treatment", "nominal_day", "reference_column_order",
                    "geo_accession", "geo_title", "filename"), "Sample metadata")
  keep <- with(x, stage == "POT" | (treatment == "AI (estrogen deprivation)" &
    ((stage == "Dormancy" & nominal_day %in% c(30, 60)) | stage == "Awakening")))
  x <- x[which(keep), , drop = FALSE]
  x$group <- ifelse(x$stage == "POT", "POT", ifelse(x$stage == "Awakening",
                    "Awakening", paste0("D", x$nominal_day)))
  x$group <- factor(x$group, levels = c("POT", "D30", "D60", "Awakening"))
  x <- x[order(x$group, x$reference_column_order), , drop = FALSE]
  for (column in c("geo_accession", "filename")) {
    if (anyNA(x[[column]]) || any(!nzchar(trimws(x[[column]]))) || anyDuplicated(x[[column]])) {
      stop("Missing, blank, or duplicate selected sample ", column)
    }
  }
  if (anyNA(x$group) || !identical(as.integer(table(x$group)), c(3L, 2L, 2L, 5L))) {
    stop("Expected 3 POT, 2 D30, 2 D60, and 5 awakening RNA samples.")
  }
  rownames(x) <- x$geo_accession
  x
}

prepare_mapping <- function(path, panel, legacy_panel = NULL) {
  annotation <- read.delim(path, stringsAsFactors = FALSE)
  if (ncol(annotation) < 2 || names(annotation)[2] != "gene_id") {
    stop("Transcript map must have transcript IDs first and gene_id second.")
  }
  names(annotation)[1] <- "transcript_id"
  strip_version <- function(x) sub("\\.[0-9]+$", "", trimws(x))
  annotation$gene_id <- strip_version(annotation$gene_id)
  tx2gene <- unique(annotation[, c("transcript_id", "gene_id")])
  if (anyNA(tx2gene) || any(tx2gene == "") || anyDuplicated(tx2gene$transcript_id)) {
    stop("Each transcript must have exactly one valid gene mapping.")
  }
  panel <- unique(panel[, c("hgnc_symbol", "ensembl_gene_id")])
  panel$ensembl_gene_id <- strip_version(panel$ensembl_gene_id)
  if (anyDuplicated(panel$hgnc_symbol) || anyDuplicated(panel$ensembl_gene_id)) {
    stop("Curation must specify one unique primary Ensembl ID for each gene.")
  }
  ids <- setNames(panel$ensembl_gene_id, panel$hgnc_symbol)

  # EHMT2 occurs on multiple alternative MHC reference sequences. Use an
  # explicit supplied grouping or derive it from the version-matched map.
  # Other genes are NOT merged merely because they share a family/name fragment.
  ehmt2_ids <- ids[["EHMT2"]]
  alias_source <- "primary_Ensembl_ID_only"
  if (!is.null(legacy_panel) && file.exists(legacy_panel)) {
    legacy <- read.csv(legacy_panel, stringsAsFactors = FALSE)
    check_columns(legacy, c("canonical_symbol", "gene_id"), "Legacy gene panel")
    records <- unique(legacy$gene_id[legacy$canonical_symbol == "EHMT2"])
    if (length(records) > 1) stop("Conflicting EHMT2 legacy mappings.")
    if (length(records) == 1 && !is.na(records)) {
      ehmt2_ids <- unique(c(ehmt2_ids, strip_version(strsplit(records, ";", fixed = TRUE)[[1]])))
      alias_source <- "legacy_panel_EHMT2_entries"
    }
  } else if ("gene_name" %in% names(annotation)) {
    ehmt2_ids <- unique(c(ehmt2_ids, annotation$gene_id[which(annotation$gene_name == "EHMT2")]))
    alias_source <- "Ensembl96_exact_gene_name_EHMT2"
  }
  present_aliases <- intersect(ehmt2_ids, tx2gene$gene_id)
  alias_log <- data.frame(original_gene_id = present_aliases,
                          analysis_gene_id = rep(ids[["EHMT2"]], length(present_aliases)),
                          source = rep(alias_source, length(present_aliases)))
  tx2gene$gene_id[tx2gene$gene_id %in% ehmt2_ids] <- ids[["EHMT2"]]
  panel$annotation_present <- panel$ensembl_gene_id %in% tx2gene$gene_id
  if (any(!panel$annotation_present)) {
    warning("Panel IDs absent from this annotation are retained as unavailable: ",
            paste(panel$hgnc_symbol[!panel$annotation_present], collapse = ", "))
  }
  list(tx2gene = tx2gene, panel = panel, ids = ids, alias_log = alias_log)
}

import_rna <- function(samples, tx2gene, quant_dir, raw_tar) {
  files <- setNames(file.path(quant_dir, samples$filename), samples$geo_accession)
  if (!all(file.exists(files))) {
    if (!file.exists(raw_tar)) stop("Missing Kallisto files. Run analysis/scripts/prepare_inputs.py or set quant_dir/raw_tar in analysis/config.R.")
    tmp <- tempfile("kallisto_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    untar(raw_tar, files = samples$filename, exdir = tmp)
    files <- setNames(file.path(tmp, samples$filename), samples$geo_accession)
  }
  if (any(!file.exists(files))) stop("Some selected Kallisto files are missing.")
  # Read IDs before import so an incomplete annotation cannot be silently used.
  quantification <- read.delim(files[1], stringsAsFactors = FALSE)
  check_columns(quantification, c("target_id", "est_counts", "tpm", "eff_length"), "Kallisto file")
  if (!all(quantification$target_id %in% tx2gene$transcript_id)) {
    stop("Kallisto transcript IDs are not fully covered by the supplied annotation. Use matching GRCh38.96 IDs.")
  }
  txi <- tximport::tximport(files, type = "kallisto", tx2gene = tx2gene,
                            countsFromAbundance = "no")
  if (!identical(colnames(txi$counts), rownames(samples))) stop("RNA sample order mismatch.")
  txi
}

panel_matrix <- function(x, ids) {
  out <- matrix(NA_real_, nrow = length(ids), ncol = ncol(x),
                dimnames = list(names(ids), colnames(x)))
  present <- ids %in% rownames(x)
  out[present, ] <- x[ids[present], , drop = FALSE]
  out
}

matrix_long <- function(x, value_name = "value") {
  out <- as.data.frame(as.table(x), stringsAsFactors = FALSE)
  names(out) <- c("gene", "sample", value_name)
  out
}

read_histones <- function(path) {
  sheets <- readxl::excel_sheets(path)
  sheet <- sheets[trimws(sheets) == "MCF7"]
  if (length(sheet) != 1L) stop("Expected one MCF7 worksheet.")
  raw <- readxl::read_excel(path, sheet = sheet, range = "A1:AH36", col_names = FALSE,
                            col_types = "text", .name_repair = "minimal")
  marks <- c("H3K9me2", "H3K27me3", "H4K20me3")
  groups <- c("POT.1" = "POT", "POT.2" = "POT", "AI 30.1" = "D30", "AI 30.2" = "D30",
               "AI 60.1" = "D60", "AI 60.2" = "D60", "AI alpha" = "Awakening", "AI gamma" = "Awakening")
  rows <- match(marks, trimws(as.character(raw[[1]])))
  columns <- match(names(groups), trimws(as.character(unlist(raw[1, ], use.names = FALSE))))
  if (anyNA(c(rows, columns))) stop("Missing selected histone mark or sample.")
  text <- as.matrix(raw[rows, columns])
  ratios <- matrix(suppressWarnings(as.numeric(text)), nrow = length(marks),
                    dimnames = list(marks, names(groups)))
  blank <- is.na(text) | trimws(text) == ""
  if (any(!blank & is.na(ratios))) stop("Nonnumeric histone ratio.")
  if (any(!is.na(ratios) & (!is.finite(ratios) | ratios <= 0))) stop("Histone ratios must be positive and finite.")
  if (anyNA(ratios[, groups == "POT", drop = FALSE])) stop("Missing histone pretreatment value.")
  log_ratios <- log2(ratios)
  centered <- sweep(log_ratios, 1, rowMeans(log_ratios[, groups == "POT", drop = FALSE]), "-")
  out <- matrix_long(centered, "change")
  names(out)[1] <- "mark"
  out$LH_ratio <- as.vector(ratios)
  out$log_LH <- as.vector(log_ratios)
  out$group <- factor(unname(groups[out$sample]), levels = c("POT", "D30", "D60", "Awakening"))
  out$mark <- factor(out$mark, levels = marks)
  out
}

summarize_histones <- function(x) {
  do.call(rbind, lapply(levels(x$mark), function(mark) {
    do.call(rbind, lapply(levels(x$group), function(group) {
      values <- x$change[x$mark == mark & x$group == group]
      values <- values[is.finite(values)]
      data.frame(mark = mark, group = group, n = length(values),
                 mean_change = if (length(values)) mean(values) else NA_real_,
                 minimum = if (length(values)) min(values) else NA_real_,
                 maximum = if (length(values)) max(values) else NA_real_)
    }))
  }))
}
