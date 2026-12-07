# Audit saved outputs without rerunning RNA-seq fitting or generating figures.
# Base R only. Default: project/results. An alternative results directory can
# be supplied as the first argument to Rscript tests/test_outputs.R.
# These checks compare saved tables to independently calculated quantities.

local({
  source_paths <- unlist(lapply(sys.frames(), function(frame) frame$ofile),
                         use.names = FALSE)
  cli_paths <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  script_path <- if (length(source_paths)) tail(source_paths, 1) else if (
    length(cli_paths)) cli_paths[1] else NA_character_
  if (!is.na(script_path) && file.exists(script_path)) {
    project_dir <- dirname(dirname(normalizePath(script_path)))
  } else {
    roots <- c(getwd(), dirname(getwd()))
    roots <- roots[file.exists(file.path(roots, "scripts", "prioritize_candidates.R"))]
    if (!length(roots)) stop("Cannot locate the project directory.")
    project_dir <- roots[1]
  }
  arguments <- commandArgs(trailingOnly = TRUE)
  results_dir <- if (length(arguments)) arguments[1] else file.path(project_dir, "results")
  read_table <- function(name) {
    path <- file.path(results_dir, "tables", paste0(name, ".csv"))
    if (!file.exists(path)) stop("Missing result: ", path, ". Run the analysis first.")
    read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  }
  same_numeric <- function(actual, expected, label, tolerance = 1e-9) {
    if (length(actual) != length(expected) || !identical(is.na(actual), is.na(expected))) {
      stop(label, ": length or missing-value mismatch.")
    }
    present <- !is.na(actual)
    if (any(abs(actual[present] - expected[present]) >
              tolerance * pmax(1, abs(expected[present])))) stop(label, ": numeric mismatch.")
  }
  split_names <- function(x) {
    if (is.na(x) || !nzchar(x)) character() else strsplit(x, ";", fixed = TRUE)[[1]]
  }
  weights <- list(D30_vs_POT = c(D30 = 1, POT = -1),
                  D60_vs_POT = c(D60 = 1, POT = -1),
                  D60_vs_D30 = c(D60 = 1, D30 = -1),
                  Aw_vs_Dormancy = c(Awakening = 1, D30 = -0.5, D60 = -0.5))
  de <- read_table("regulator_differential_expression")
  evidence <- read_table("candidate_evidence_by_contrast")
  candidates <- read_table("prioritized_candidate_regulators")
  histone <- read_table("histone_individual_measurements")
  ptm <- read_table("histone_contrasts_descriptive")
  stopifnot(!anyDuplicated(de[c("gene", "comparison")]),
            !anyDuplicated(evidence[c("hgnc_symbol", "measured_mark", "comparison")]),
            !anyDuplicated(candidates[c("hgnc_symbol", "measured_mark")]),
            all(table(de$gene) == length(weights)),
            nrow(evidence) == nrow(candidates) * length(weights))

  # Recalculate BH using ALL genome-wide P values before aligning panel rows.
  genome_sizes <- integer(length(weights)); names(genome_sizes) <- names(weights)
  for (comparison in names(weights)) {
    genome <- read_table(paste0("genomewide_", comparison))
    genome_sizes[comparison] <- nrow(genome)
    stopifnot(!anyDuplicated(genome$gene_id), all(genome$comparison == comparison))
    same_numeric(genome$padj, p.adjust(genome$pvalue, method = "BH"),
                 paste(comparison, "genome-wide BH"))
    panel <- de[de$comparison == comparison, ]
    index <- match(panel$gene_id, genome$gene_id)
    for (column in c("log2FoldChange", "lfcSE", "stat", "pvalue", "padj")) {
      same_numeric(panel[[column]], genome[[column]][index],
                   paste(comparison, column, "panel/genome alignment"))
    }
    stopifnot(all(panel$status[is.na(index)] %in%
                    c("filtered_low_counts", "annotation_or_import_missing")))
  }
  d30 <- de[de$comparison == "D30_vs_POT", ]
  d60 <- de[de$comparison == "D60_vs_POT", ]
  within <- de[de$comparison == "D60_vs_D30", ]
  same_numeric(within$log2FoldChange,
               d60$log2FoldChange[match(within$gene, d60$gene)] -
                 d30$log2FoldChange[match(within$gene, d30$gene)],
               "D60/D30 coefficient difference")

  # Enumerate every observed replicate combination independently. The minimum
  # and maximum combination contrasts must match the exported observed range.
  for (i in seq_len(nrow(ptm))) {
    w <- weights[[ptm$comparison[i]]]
    observations <- lapply(names(w), function(stage) {
      x <- histone$change[histone$mark == ptm$mark[i] & histone$group == stage]
      x[is.finite(x)]
    })
    n <- lengths(observations)
    stopifnot(ptm$ptm_min_stage_n[i] == min(n), ptm$ptm_total_n[i] == sum(n))
    if (all(n > 0)) {
      combinations <- as.matrix(expand.grid(observations, KEEP.OUT.ATTRS = FALSE))
      possible_changes <- as.vector(combinations %*% w)
      same_numeric(ptm$ptm_mean_change[i], mean(possible_changes), "PTM contrast mean")
      same_numeric(ptm$ptm_range_low[i], min(possible_changes), "PTM range minimum")
      same_numeric(ptm$ptm_range_high[i], max(possible_changes), "PTM range maximum")
      expected_class <- if (min(n) == 1L) "limited_n" else if (
        min(possible_changes) > 1e-8 || max(possible_changes) < -1e-8) {
          "replicated_separated"
        } else "replicated_overlap"
      stopifnot(ptm$ptm_evidence[i] == expected_class)
    } else stopifnot(is.na(ptm$ptm_mean_change[i]), ptm$ptm_evidence[i] == "missing_stage")
  }

  rna_index <- match(paste(evidence$hgnc_symbol, evidence$comparison),
                     paste(de$gene, de$comparison))
  same_numeric(evidence$rna_log2FC, de$log2FoldChange[rna_index], "Evidence/RNA effect alignment")
  same_numeric(evidence$rna_padj, de$padj[rna_index], "Evidence/RNA FDR alignment")
  stopifnot(!any(evidence$strong_directional_evidence[evidence$ptm_min_stage_n < 2], na.rm = TRUE))
  stopifnot(!any(evidence$strong_directional_evidence[
    evidence$rna_evidence != "FDR_supported"], na.rm = TRUE))
  stopifnot(!any(evidence$strong_directional_evidence[
    evidence$relationship != "direct"], na.rm = TRUE))
  same_numeric(evidence$expected_ptm_direction,
               evidence$rna_direction * evidence$direction, "Explicit reaction sign rule")

  # All concordant AND discordant rows must appear in the candidate summary.
  for (i in seq_len(nrow(candidates))) {
    rows <- evidence[evidence$hgnc_symbol == candidates$hgnc_symbol[i] &
                       evidence$measured_mark == candidates$measured_mark[i], ]
    concordant <- rows$direction_match == "concordant"
    discordant <- rows$direction_match == "discordant"
    strong <- rows$strong_directional_evidence
    stopifnot(candidates$n_evaluable_contrasts[i] == sum(concordant | discordant),
              candidates$n_strong_evidence_contrasts[i] == sum(strong),
              candidates$n_strong_concordant[i] == sum(strong & concordant),
              candidates$n_strong_discordant[i] == sum(strong & discordant),
              setequal(split_names(candidates$concordant_contrasts[i]), rows$comparison[concordant]),
              setequal(split_names(candidates$discordant_contrasts[i]), rows$comparison[discordant]),
              setequal(split_names(candidates$strong_concordant_contrasts[i]), rows$comparison[strong & concordant]),
              setequal(split_names(candidates$strong_discordant_contrasts[i]), rows$comparison[strong & discordant]),
              setequal(split_names(candidates$descriptive_only_contrasts[i]),
                         rows$comparison[(concordant | discordant) & !strong]))
    if (any(concordant) && any(discordant)) stopifnot(candidates$priority_class[i] == "mixed")
    if (!any(strong) && any(concordant | discordant) &&
        !(any(concordant) && any(discordant))) stopifnot(candidates$priority_class[i] == "limited")
  }
  expected_order <- with(candidates, order(-n_strong_evidence_contrasts,
    -n_evaluable_contrasts, rna_min_padj, -rna_max_abs_log2FC, -ptm_max_abs_mean_change,
    hgnc_symbol, measured_mark, na.last = TRUE))
  stopifnot(identical(expected_order, seq_len(nrow(candidates))),
            identical(candidates$descriptive_rank, seq_len(nrow(candidates))))
  message("PASS: genome-wide BH, panel alignment, D60/D30, enumerated PTM ranges, ",
          "n=1 restrictions, evidence alignment, support/conflict retention, and ranking.")
  message("Genome-wide rows: ", paste(names(genome_sizes), genome_sizes, sep = "=", collapse = "; "))
  message("Panel rows: ", nrow(de), "; evidence rows: ", nrow(evidence),
          "; candidate rows: ", nrow(candidates), ".")
})
