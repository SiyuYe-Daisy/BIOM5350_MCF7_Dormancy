# Reproducible unit checks for descriptive candidate prioritization.
# Run from any directory: Rscript /path/to/project/tests/test_prioritization.R
# Or source this file in RStudio. Only base R is required.
# All values below are synthetic fixtures, not results from the study.

local({
  source_paths <- unlist(lapply(sys.frames(), function(frame) frame$ofile),
                         use.names = FALSE)
  cli_paths <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  script_path <- if (length(source_paths)) tail(source_paths, 1) else if (
    length(cli_paths)) cli_paths[1] else NA_character_
  if (!is.na(script_path) && file.exists(script_path)) {
    project_dir <- dirname(dirname(normalizePath(script_path)))
  } else {
    possible_roots <- c(getwd(), dirname(getwd()))
    possible_roots <- possible_roots[file.exists(file.path(
      possible_roots, "scripts", "prioritize_candidates.R"))]
    if (!length(possible_roots)) stop("Cannot locate scripts/prioritize_candidates.R.")
    project_dir <- possible_roots[1]
  }
  source(file.path(project_dir, "scripts", "prioritize_candidates.R"), local = TRUE)

  contrasts <- default_epigenetic_contrasts()
  ptm <- data.frame(
    mark = "H3K9me2",
    group = factor(rep(c("POT", "D30", "D60", "Awakening"), each = 2),
                   levels = c("POT", "D30", "D60", "Awakening")),
    sample = paste0("sample", 1:8),
    change = c(0, 0.1, 1, 1.1, 2, 2.1, 0.5, 0.6)
  )
  map <- data.frame(
    hgnc_symbol = c("CONCORDANT", "DISCORDANT", "MIXED", "NONSIGNIFICANT",
                    "AMBIGUOUS", "INDIRECT"),
    measured_mark = "H3K9me2",
    role = "writer",
    exact_reaction = "Synthetic reaction for a test fixture",
    relationship = c(rep("direct", 5), "indirect"),
    direction = c(1, 1, 1, 1, NA, 1),
    evidence_class = "reviewed_biochemistry",
    source_urls = "synthetic_source",
    notes = "Synthetic fixture; not a curated biological claim.",
    stringsAsFactors = FALSE
  )
  rna <- expand.grid(comparison = names(contrasts), gene = map$hgnc_symbol,
                      stringsAsFactors = FALSE)
  rna$log2FoldChange <- rep(c(1, 1, 1, -1), nrow(map))
  rna$log2FoldChange[rna$gene == "DISCORDANT"] <- c(-1, -1, -1, 1)
  rna$log2FoldChange[rna$gene == "MIXED"] <- c(1, 1, -1, -1)
  rna$padj <- 0.01
  rna$padj[rna$gene == "NONSIGNIFICANT"] <- 0.5
  rna$status <- "tested"
  result <- prioritize_candidates(rna, ptm, map)
  candidates <- result$prioritized_candidates

  # The mean contrasts and observed ranges must use the same stage weights.
  stopifnot(max(abs(result$ptm_contrasts$ptm_mean_change - c(1, 2, 1, -1))) < 1e-10)
  stopifnot(max(abs(result$ptm_contrasts$ptm_range_low - c(0.9, 1.9, 0.9, -1.1))) < 1e-10)
  stopifnot(max(abs(result$ptm_contrasts$ptm_range_high - c(1.1, 2.1, 1.1, -0.9))) < 1e-10)
  stopifnot(all(result$ptm_contrasts$ptm_evidence == "replicated_separated"))

  # Opposite and mixed patterns are retained and carry equal evidence weight.
  expected_classes <- c(CONCORDANT = "concordant", DISCORDANT = "conflict_only",
                         MIXED = "mixed", NONSIGNIFICANT = "limited",
                         AMBIGUOUS = "ambiguous", INDIRECT = "limited")
  observed_classes <- setNames(candidates$priority_class, candidates$hgnc_symbol)
  stopifnot(identical(unname(observed_classes[names(expected_classes)]),
                      unname(expected_classes)))
  strong_genes <- c("CONCORDANT", "DISCORDANT", "MIXED")
  stopifnot(all(candidates$n_strong_evidence_contrasts[
    candidates$hgnc_symbol %in% strong_genes] == 4))
  stopifnot(candidates$n_strong_concordant[candidates$hgnc_symbol == "MIXED"] == 3)
  stopifnot(candidates$n_strong_discordant[candidates$hgnc_symbol == "MIXED"] == 1)
  stopifnot(all(candidates$source_urls == "synthetic_source"))

  # Nonsignificance never becomes an absence-of-effect or strong-support claim.
  nonsignificant <- result$evidence_by_contrast[
    result$evidence_by_contrast$hgnc_symbol == "NONSIGNIFICANT", ]
  stopifnot(all(nonsignificant$rna_evidence == "inconclusive"))
  stopifnot(all(nonsignificant$evidence_tier == "descriptive"))
  stopifnot(!any(nonsignificant$strong_directional_evidence))
  stopifnot("descriptive_only_contrasts" %in% names(candidates))
  stopifnot(all(grepl("nonsignificant RNA is inconclusive", candidates$interpretation_note)))

  # A single observed D30 value limits every contrast that uses that stage.
  ptm_one <- ptm
  ptm_one$change[4] <- NA_real_
  one <- prioritize_candidates(rna, ptm_one, map)
  stopifnot(identical(one$ptm_contrasts$ptm_evidence,
                      c("limited_n", "replicated_separated", "limited_n", "limited_n")))
  stopifnot(one$prioritized_candidates$n_strong_evidence_contrasts[
    one$prioritized_candidates$hgnc_symbol == "CONCORDANT"] == 1)

  # A stage with no observations cannot contribute a PTM contrast estimate.
  ptm_none <- ptm
  ptm_none$change[3:4] <- NA_real_
  none <- prioritize_candidates(rna, ptm_none, map)
  stopifnot(identical(none$ptm_contrasts$ptm_evidence,
                      c("missing_stage", "replicated_separated", "missing_stage", "missing_stage")))
  stopifnot(all(is.na(none$ptm_contrasts$ptm_mean_change[c(1, 3, 4)])))

  # A positive mean with overlapping observed ranges remains descriptive.
  ptm_overlap <- ptm
  ptm_overlap$change[1:4] <- c(0, 2, 1, 3)
  overlap <- prioritize_candidates(rna, ptm_overlap, map)
  stopifnot(overlap$ptm_contrasts$ptm_evidence[1] == "replicated_overlap")
  stopifnot(overlap$ptm_contrasts$ptm_mean_change[1] == 1)

  # Missing RNA is visibly unavailable; it is not silently treated as zero.
  missing <- prioritize_candidates(rna[-1, ], ptm, map)
  stopifnot(missing$evidence_by_contrast$rna_status[1] == "missing_result")
  stopifnot(missing$evidence_by_contrast$direction_match[1] == "unavailable")
  ptm_zero <- ptm
  ptm_zero$change <- 0
  zero <- prioritize_candidates(rna, ptm_zero, map)
  stopifnot(all(zero$prioritized_candidates$n_evaluable_contrasts == 0))

  # Per-mark baseline centering cancels in all zero-sum stage contrasts.
  shifted <- ptm
  shifted$change <- shifted$change + 10
  shifted_result <- prioritize_candidates(rna, shifted, map)
  stopifnot(max(abs(shifted_result$ptm_contrasts$ptm_mean_change -
                     result$ptm_contrasts$ptm_mean_change)) < 1e-10)
  uncentered <- ptm
  names(uncentered)[names(uncentered) == "change"] <- "log_LH"
  uncentered_result <- prioritize_candidates(rna, uncentered, map)
  stopifnot(all(uncentered_result$ptm_contrasts$ptm_value_column == "log_LH"))

  # Explicit direction, rather than writer/eraser label, controls sign prediction.
  eraser_map <- map[1, , drop = FALSE]
  eraser_map$role <- "eraser"
  eraser_map$direction <- -1
  eraser <- prioritize_candidates(rna, ptm, eraser_map)
  stopifnot(all(eraser$evidence_by_contrast$direction_match == "discordant"))
  boundary <- prioritize_candidates(rna, ptm, map, fdr_cutoff = 0.01)
  stopifnot(!any(boundary$evidence_by_contrast$rna_fdr_supported))

  # Invalid or duplicated inputs must fail instead of changing sample counts.
  expect_error <- function(expr) {
    failed <- tryCatch({ force(expr); FALSE }, error = function(error) TRUE)
    if (!failed) stop("Expected invalid fixture to fail validation.")
  }
  expect_error(prioritize_candidates(rbind(rna, rna[1, ]), ptm, map))
  expect_error(prioritize_candidates(rna, rbind(ptm, ptm[1, ]), map))
  bad_map <- map
  bad_map$direction[1] <- 2
  expect_error(prioritize_candidates(rna, ptm, bad_map))
  expect_error(summarize_ptm_contrasts(ptm, list(invalid = c(D30 = 1, POT = -0.5))))

  message("PASS: prioritization contrasts, ranges, classification, missingness, ",
          "sample counts, FDR boundary, sign rules, baseline invariance, and input validation.")
})
