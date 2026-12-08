# Run from any folder: Rscript tests/test_workflow.R
# These checks exercise the actual workflow helpers, not replacement functions.
arguments <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", arguments, value = TRUE))
if (length(script) != 1L) stop("Run this test with Rscript.")
project_dir <- dirname(dirname(normalizePath(script)))
source(file.path(project_dir, "scripts", "workflow_helpers.R"))

assert_error <- function(expression, pattern) {
  text <- tryCatch({ force(expression); NULL }, error = conditionMessage)
  if (is.null(text) || !grepl(pattern, text, fixed = TRUE)) {
    stop("Expected error containing '", pattern, "'; received: ", text)
  }
}
write_fixture <- function(x, extension = ".csv") {
  path <- tempfile(fileext = extension)
  if (extension == ".csv") write.csv(x, path, row.names = FALSE) else {
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  path
}
without_warnings <- function(expression) {
  withCallingHandlers(expression, warning = function(w) invokeRestart("muffleWarning"))
}

# Missing panel genes must remain NA rows, not drop or reorder observed genes.
x <- matrix(c(2, 5, 3, 7, 11, 13), nrow = 2,
             dimnames = list(c("gene_A", "gene_B"), c("s1", "s2", "s3")))
ids <- c(B = "gene_B", Missing = "absent_gene", A = "gene_A")
y <- panel_matrix(x, ids)
stopifnot(identical(dim(y), c(3L, 3L)), identical(rownames(y), names(ids)),
          identical(colnames(y), colnames(x)), all(is.na(y["Missing", ])),
          identical(unname(y["B", ]), unname(x["gene_B", ])),
          identical(unname(y["A", ]), unname(x["gene_A", ])))
all_missing <- panel_matrix(x[, "s1", drop = FALSE], c(Z = "absent"))
stopifnot(identical(dim(all_missing), c(1L, 1L)), is.na(all_missing[1, 1]))
long <- matrix_long(y, "value")
stopifnot(long$value[long$gene == "A" & long$sample == "s2"] == 3,
          is.na(long$value[long$gene == "Missing" & long$sample == "s3"]))
cat("PASS: panel_matrix and matrix_long preserve missing genes, names, order, and dimensions\n")

# Include excluded stages/treatments and shuffle rows to test selection/order.
intended <- data.frame(
  stage = c(rep("POT", 3), rep("Dormancy", 4), rep("Awakening", 5)),
  treatment = c(rep(NA_character_, 3), rep("AI (estrogen deprivation)", 9)),
  nominal_day = c(rep(NA_real_, 3), 30, 30, 60, 60, rep(NA_real_, 5)),
  reference_column_order = 12:1, geo_accession = paste0("keep", 1:12),
  geo_title = paste0("sample", 1:12), filename = paste0("sample", 1:12, ".tsv.gz")
)
excluded <- data.frame(
  stage = c("Dormancy", "Awakening", "Latency", "TEP", "Dormancy", NA_character_),
  treatment = c("Tamoxifen", "Tamoxifen", rep("AI (estrogen deprivation)", 3), NA_character_),
  nominal_day = c(30, NA, 14, NA, 90, NA), reference_column_order = 13:18,
  geo_accession = paste0("reject", 1:6), geo_title = paste0("other", 1:6),
  filename = paste0("other", 1:6, ".tsv.gz")
)
set.seed(5350)
metadata <- rbind(intended, excluded)
selected <- read_samples(write_fixture(metadata[sample(nrow(metadata)), ]))
stopifnot(setequal(selected$geo_accession, intended$geo_accession), nrow(selected) == 12L,
          identical(as.integer(table(selected$group)), c(3L, 2L, 2L, 5L)),
          identical(rownames(selected), selected$geo_accession))
assert_error(read_samples(write_fixture(metadata[-1, ])), "Expected 3 POT")
invalid <- metadata; invalid$filename[1] <- " "
assert_error(read_samples(write_fixture(invalid)), "Missing, blank, or duplicate")
cat("PASS: sample selection, stage counts, blank identifiers, and ordering\n")

# Annotation-based EHMT2 grouping must be confined to the correct gene.
annotation <- data.frame(
  transcript_id = c("tx1", "tx2", "tx3", "tx4"),
  gene_id = c("EHMT1_ID.2", "EHMT2_ID", "EHMT2_ALT", "OTHER_ID"),
  gene_name = c("EHMT1", "EHMT2", "EHMT2", "OTHER")
)
panel <- data.frame(hgnc_symbol = c("EHMT1", "EHMT2", "EZH1"),
                     ensembl_gene_id = c("EHMT1_ID", "EHMT2_ID", "EZH1_ID"))
mapping <- without_warnings(prepare_mapping(write_fixture(annotation, ".tsv"), panel))
stopifnot(mapping$tx2gene$gene_id[1] == "EHMT1_ID",
          identical(mapping$tx2gene$gene_id[2:3], rep("EHMT2_ID", 2)),
          mapping$tx2gene$gene_id[4] == "OTHER_ID",
          identical(mapping$panel$annotation_present, c(TRUE, TRUE, FALSE)),
          setequal(mapping$alias_log$original_gene_id, c("EHMT2_ID", "EHMT2_ALT")))
conflict <- rbind(annotation, data.frame(transcript_id = "tx1", gene_id = "OTHER_ID", gene_name = "OTHER"))
assert_error(prepare_mapping(write_fixture(conflict, ".tsv"), panel), "Each transcript must have exactly one")
# Absence of EHMT2 must be reported as unavailable, without crashing alias-log creation.
missing_ehmt2 <- without_warnings(prepare_mapping(write_fixture(annotation[c(1, 4), ], ".tsv"), panel))
stopifnot(nrow(missing_ehmt2$alias_log) == 0L,
          identical(missing_ehmt2$panel$annotation_present, c(TRUE, FALSE, FALSE)))
version_collision <- data.frame(hgnc_symbol = c("EHMT2", "Other"),
                                 ensembl_gene_id = c("EHMT2_ID.1", "EHMT2_ID.2"))
assert_error(prepare_mapping(write_fixture(annotation, ".tsv"), version_collision), "unique primary Ensembl ID")
cat("PASS: EHMT2 aliases, missing annotation, transcript conflicts, and version-normalized ID uniqueness\n")

# Empty stage summaries must report n=0 and NA, never NaN/Inf or an invented zero.
synthetic <- data.frame(
  mark = factor(rep("test", 4)),
  group = factor(c("POT", "POT", "D30", "D30"), levels = c("POT", "D30", "D60", "Awakening")),
  change = c(-1, 1, NA_real_, NA_real_)
)
summary <- summarize_histones(synthetic)
stopifnot(identical(summary$n, c(2L, 0L, 0L, 0L)), summary$mean_change[1] == 0,
          all(is.na(summary$mean_change[-1])), all(is.na(summary$minimum[-1])),
          all(is.na(summary$maximum[-1])))
cat("PASS: histone summary counts missing measurements and preserves unavailable means\n")

# Check the published workbook when it is available after data preparation.
workbook <- file.path(project_dir, "data", "histone", "table8.xlsx")
if (file.exists(workbook)) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl for workbook tests.")
  histone <- read_histones(workbook)
  summary <- summarize_histones(histone)
  stopifnot(nrow(histone) == 24L, sum(is.na(histone$LH_ratio)) == 2L,
            identical(as.character(histone$sample[is.na(histone$LH_ratio)]), c("AI 30.1", "AI 60.1")),
            all(as.character(histone$mark[is.na(histone$LH_ratio)]) == "H3K27me3"))
  expected_n <- ifelse(summary$mark == "H3K27me3" & summary$group %in% c("D30", "D60"), 1L, 2L)
  stopifnot(identical(summary$n, expected_n),
            all(abs(summary$mean_change[summary$group == "POT"]) < 1e-12))
  # Independently checked source cells: H3K27me3 has just AI 30.2 at D30.
  pot_geomean <- sqrt(0.9106648672304887 * 0.9337154810701541)
  expected_D30 <- log2(1.7827452804150956 / pot_geomean)
  expected_D60 <- log2(0.2751879058869483 / pot_geomean)
  stopifnot(abs(summary$mean_change[summary$mark == "H3K27me3" & summary$group == "D30"] - expected_D30) < 1e-10,
            abs(summary$mean_change[summary$mark == "H3K27me3" & summary$group == "D60"] - expected_D60) < 1e-10)
  cat("PASS: actual Table 8 values, missing cells, sample labels, geometric-mean baseline, and n\n")
} else {
  cat("SKIP: actual Table 8 unavailable; run data preparation to enable workbook check\n")
}

actual_metadata <- file.path(project_dir, "data", "inputs", "sample_metadata.csv")
if (file.exists(actual_metadata)) {
  actual <- read_samples(actual_metadata)
  expected_ids <- c("GSM7451128", "GSM7451129", "GSM7451130", "GSM7451145", "GSM7451147", "GSM7451151",
                    "GSM7451152", "GSM7451163", "GSM7451168", "GSM7451170", "GSM7451171", "GSM7451172")
  stopifnot(setequal(actual$geo_accession, expected_ids))
  cat("PASS: prepared metadata selects the independently verified 12 GEO accessions\n")
}
cat("All workflow helper tests passed.\n")
