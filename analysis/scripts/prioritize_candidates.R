# Descriptive prioritization of RNA / histone-PTM candidate relationships.
# Pure base R: sourcing this file defines functions but does not run analysis.
#
# INPUTS to prioritize_candidates():
# rna_results: gene, comparison, log2FoldChange, padj; optional status.
# histone_data: mark, group, and change (centered log2 L/H) or log_LH.
#   Optional sample identifies observations and is checked for duplicates.
# gene_mark_map: hgnc_symbol, measured_mark, role, exact_reaction,
#   relationship (direct|indirect|context), direction (+1|-1|NA).
#   direction describes the expected effect of INCREASED regulator activity on
#   the measured mark. RNA is only a proxy, not a measurement of that activity.
#   Additional fields (e.g. evidence_class, source_urls, notes) are preserved.
#
# OUTPUT: a list with evidence_by_contrast, prioritized_candidates,
# and ptm_contrasts. No files or figures are written by these functions.
#
# IMPORTANT: the four stage contrasts reuse samples and are not independent
# replications. Their counts describe coverage of related comparisons, not an
# independent evidence count, a statistical test, or a causal/dominance score.

default_epigenetic_contrasts <- function() {
  list(
    D30_vs_POT = c(D30 = 1, POT = -1),
    D60_vs_POT = c(D60 = 1, POT = -1),
    D60_vs_D30 = c(D60 = 1, D30 = -1),
    Aw_vs_Dormancy = c(Awakening = 1, D30 = -0.5, D60 = -0.5)
  )
}

.pc_require_columns <- function(data, columns, label) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop(label, " is missing: ", paste(missing, collapse = ", "))
  }
}

.pc_sign <- function(x, tolerance) {
  result <- rep(NA_integer_, length(x))
  valid <- is.finite(x)
  result[valid] <- ifelse(abs(x[valid]) <= tolerance, 0L,
                          ifelse(x[valid] > 0, 1L, -1L))
  result
}

.pc_extreme <- function(x, fun) {
  x <- x[is.finite(x)]
  if (length(x)) fun(x) else NA_real_
}

.pc_validate_contrasts <- function(contrasts) {
  if (!is.list(contrasts) || !length(contrasts) ||
      is.null(names(contrasts)) || anyNA(names(contrasts)) ||
      any(!nzchar(names(contrasts))) || anyDuplicated(names(contrasts))) {
    stop("contrasts must be a named, nonempty list with unique names.")
  }
  for (comparison in names(contrasts)) {
    weights <- contrasts[[comparison]]
    if (!is.numeric(weights) || is.null(names(weights)) ||
        any(!is.finite(weights)) || any(weights == 0) ||
        anyNA(names(weights)) || any(!nzchar(names(weights))) ||
        anyDuplicated(names(weights)) ||
        !any(weights > 0) || !any(weights < 0) ||
        abs(sum(weights)) > 1e-10) {
      stop("Invalid stage contrast: ", comparison,
           ". Use unique group names, nonzero finite weights, and sum(weights)=0.")
    }
  }
}

# Each PTM contrast is a weighted difference of stage mean log2 values.
# Its range spans ALL combinations of observed values from the contributing
# stages. This is an observed-replicate range, NOT a confidence interval.
# A range excluding zero is only called replicated_separated when EVERY
# contributing stage contains at least two observed values.
summarize_ptm_contrasts <- function(histone_data,
                                    contrasts = default_epigenetic_contrasts(),
                                    value_column = NULL,
                                    zero_tolerance = 1e-8) {
  .pc_validate_contrasts(contrasts)
  .pc_require_columns(histone_data, c("mark", "group"), "histone_data")
  if (is.null(value_column)) {
    if ("change" %in% names(histone_data)) value_column <- "change"
    else if ("log_LH" %in% names(histone_data)) value_column <- "log_LH"
    else stop("histone_data needs change or log_LH values on the log2 scale.")
  }
  .pc_require_columns(histone_data, value_column, "histone_data")
  values <- histone_data[[value_column]]
  if (!is.numeric(values) || any(!is.na(values) & !is.finite(values))) {
    stop("PTM values must be numeric log2 values, finite or missing.")
  }
  if (!is.numeric(zero_tolerance) || length(zero_tolerance) != 1L ||
      !is.finite(zero_tolerance) || zero_tolerance < 0) {
    stop("zero_tolerance must be one finite nonnegative number.")
  }
  if (!nrow(histone_data) || anyNA(histone_data[c("mark", "group")]) ||
      any(!nzchar(as.character(histone_data$mark))) ||
      any(!nzchar(as.character(histone_data$group)))) {
    stop("histone_data needs nonmissing mark/group labels and at least one row.")
  }
  if ("sample" %in% names(histone_data)) {
    if (anyNA(histone_data$sample) ||
        anyDuplicated(histone_data[c("mark", "sample")])) {
      stop("Each PTM mark/sample pair must identify one observation.")
    }
    sample_groups <- unique(histone_data[c("sample", "group")])
    if (anyDuplicated(sample_groups$sample)) {
      stop("A PTM sample is assigned to more than one stage.")
    }
  }

  output <- list()
  for (mark in unique(as.character(histone_data$mark))) {
    for (comparison in names(contrasts)) {
      weights <- contrasts[[comparison]]
      stage_values <- lapply(names(weights), function(group) {
        values[histone_data$mark == mark & histone_data$group == group]
      })
      names(stage_values) <- names(weights)
      n_missing <- vapply(stage_values, function(x) sum(is.na(x)), integer(1))
      stage_values <- lapply(stage_values, function(x) x[!is.na(x)])
      n <- lengths(stage_values)
      complete <- all(n > 0L)
      mean_change <- lower <- upper <- NA_real_
      evidence <- "missing_stage"
      if (complete) {
        means <- vapply(stage_values, mean, numeric(1))
        minima <- vapply(stage_values, min, numeric(1))
        maxima <- vapply(stage_values, max, numeric(1))
        mean_change <- sum(weights * means)
        lower <- sum(weights * ifelse(weights > 0, minima, maxima))
        upper <- sum(weights * ifelse(weights > 0, maxima, minima))
        separated <- lower > zero_tolerance || upper < -zero_tolerance
        evidence <- if (any(n < 2L)) "limited_n" else if (separated) {
          "replicated_separated"
        } else "replicated_overlap"
      }
      output[[length(output) + 1L]] <- data.frame(
        mark = mark,
        comparison = comparison,
        ptm_value_column = value_column,
        ptm_mean_change = mean_change,
        ptm_range_low = lower,
        ptm_range_high = upper,
        ptm_min_stage_n = min(n),
        ptm_total_n = sum(n),
        ptm_stage_n = paste(names(n), n, sep = "=", collapse = ";"),
        ptm_stage_missing_n = paste(names(n_missing), n_missing,
                                   sep = "=", collapse = ";"),
        ptm_missing_groups = paste(names(n)[n == 0L], collapse = ";"),
        ptm_evidence = evidence,
        ptm_direction = .pc_sign(mean_change, zero_tolerance),
        stringsAsFactors = FALSE
      )
    }
  }
  result <- do.call(rbind, output)
  rownames(result) <- NULL
  result
}

prioritize_candidates <- function(rna_results, histone_data, gene_mark_map,
                                  contrasts = default_epigenetic_contrasts(),
                                  fdr_cutoff = 0.05,
                                  ptm_value_column = NULL,
                                  zero_tolerance = 1e-8) {
  .pc_validate_contrasts(contrasts)
  .pc_require_columns(rna_results,
                      c("gene", "comparison", "log2FoldChange", "padj"),
                      "rna_results")
  .pc_require_columns(gene_mark_map,
                      c("hgnc_symbol", "measured_mark", "role", "exact_reaction",
                        "relationship", "direction"), "gene_mark_map")
  if (!nrow(gene_mark_map) ||
      anyNA(gene_mark_map[c("hgnc_symbol", "measured_mark", "relationship")]) ||
      anyDuplicated(gene_mark_map[c("hgnc_symbol", "measured_mark")])) {
    stop("gene_mark_map needs one uniquely identified row per gene/mark pair.")
  }
  if (any(!gene_mark_map$relationship %in% c("direct", "indirect", "context"))) {
    stop("relationship must be direct, indirect, or context.")
  }
  original_direction <- gene_mark_map$direction
  direction <- suppressWarnings(as.numeric(as.character(original_direction)))
  if (any(!is.na(original_direction) & is.na(direction)) ||
      any(!is.na(direction) & !direction %in% c(-1, 1))) {
    stop("Mapping direction must be +1, -1, or NA.")
  }
  gene_mark_map$direction <- direction
  if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
      !is.finite(fdr_cutoff) || fdr_cutoff <= 0 || fdr_cutoff >= 1) {
    stop("fdr_cutoff must lie strictly between 0 and 1.")
  }
  if (anyNA(rna_results[c("gene", "comparison")]) ||
      anyDuplicated(rna_results[c("gene", "comparison")])) {
    stop("RNA results must contain unique, nonmissing gene/comparison pairs.")
  }
  if (!is.numeric(rna_results$log2FoldChange) || !is.numeric(rna_results$padj) ||
      any(!is.na(rna_results$log2FoldChange) & !is.finite(rna_results$log2FoldChange)) ||
      any(!is.na(rna_results$padj) &
          (!is.finite(rna_results$padj) | rna_results$padj < 0 | rna_results$padj > 1))) {
    stop("RNA log2FoldChange and padj must be valid numeric values or NA.")
  }
  ptm <- summarize_ptm_contrasts(histone_data, contrasts, ptm_value_column,
                                 zero_tolerance)
  k <- length(contrasts)
  evidence <- gene_mark_map[rep(seq_len(nrow(gene_mark_map)), each = k), , drop = FALSE]
  evidence$mapping_row <- rep(seq_len(nrow(gene_mark_map)), each = k)
  evidence$comparison <- rep(names(contrasts), times = nrow(gene_mark_map))
  rna_index <- match(paste(evidence$hgnc_symbol, evidence$comparison, sep = "\r"),
                     paste(rna_results$gene, rna_results$comparison, sep = "\r"))
  evidence$rna_log2FC <- rna_results$log2FoldChange[rna_index]
  evidence$rna_padj <- rna_results$padj[rna_index]
  evidence$rna_status <- if ("status" %in% names(rna_results)) {
    as.character(rna_results$status[rna_index])
  } else ifelse(is.na(rna_index), "missing_result", "status_not_supplied")
  evidence$rna_status[is.na(rna_index)] <- "missing_result"
  ptm_index <- match(paste(evidence$measured_mark, evidence$comparison, sep = "\r"),
                     paste(ptm$mark, ptm$comparison, sep = "\r"))
  for (column in setdiff(names(ptm), c("mark", "comparison"))) {
    evidence[[column]] <- ptm[[column]][ptm_index]
  }
  evidence$rna_direction <- .pc_sign(evidence$rna_log2FC, zero_tolerance)
  evidence$expected_ptm_direction <- evidence$rna_direction * evidence$direction
  evidence$rna_fdr_supported <- !is.na(evidence$rna_padj) &
    evidence$rna_padj < fdr_cutoff & is.finite(evidence$rna_log2FC)
  evidence$rna_evidence <- ifelse(is.na(evidence$rna_padj), "FDR_unavailable",
                                 ifelse(evidence$rna_fdr_supported,
                                        "FDR_supported", "inconclusive"))
  evidence$direction_match <- "unavailable"
  evidence$direction_match[is.na(evidence$direction)] <- "ambiguous_mapping"
  available <- !is.na(evidence$expected_ptm_direction) & !is.na(evidence$ptm_direction)
  nonzero <- available & evidence$expected_ptm_direction != 0 & evidence$ptm_direction != 0
  evidence$direction_match[available & !nonzero] <- "zero_direction"
  evidence$direction_match[nonzero] <- ifelse(
    evidence$expected_ptm_direction[nonzero] == evidence$ptm_direction[nonzero],
    "concordant", "discordant")
  evidence$well_supported_measurements <- evidence$rna_fdr_supported &
    !is.na(evidence$ptm_evidence) & evidence$ptm_evidence == "replicated_separated"
  # Strong is a descriptive evidence tier, not a causal or statistical claim.
  # Indirect/context relationships remain descriptive even with clear data.
  evidence$strong_directional_evidence <- evidence$well_supported_measurements &
    evidence$relationship == "direct" &
    evidence$direction_match %in% c("concordant", "discordant")
  if ("evidence_class" %in% names(evidence)) {
    evidence$strong_directional_evidence <- evidence$strong_directional_evidence &
      !is.na(evidence$evidence_class) & evidence$evidence_class == "reviewed_biochemistry"
  }
  evidence$evidence_tier <- ifelse(evidence$strong_directional_evidence, "strong",
                                  ifelse(evidence$direction_match %in%
                                           c("concordant", "discordant"),
                                         "descriptive", "not_directionally_evaluable"))
  rownames(evidence) <- NULL

  candidates <- lapply(seq_len(nrow(gene_mark_map)), function(i) {
    rows <- evidence[evidence$mapping_row == i, , drop = FALSE]
    concordant <- rows$direction_match == "concordant"
    discordant <- rows$direction_match == "discordant"
    strong <- rows$strong_directional_evidence
    evaluable <- concordant | discordant
    names_for <- function(selected) paste(rows$comparison[selected], collapse = ";")
    direction_pattern <- if (any(concordant) && any(discordant)) "mixed" else if (
      any(concordant)) "concordant_only" else if (any(discordant)) "discordant_only" else "none"
    priority_class <- if (is.na(gene_mark_map$direction[i])) "ambiguous" else if (
      !any(evaluable)) "unavailable_or_zero" else if (direction_pattern == "mixed") {
        "mixed"
      } else if (!any(strong)) "limited" else if (any(discordant)) "conflict_only" else "concordant"
    summary <- data.frame(
      priority_class = priority_class,
      direction_pattern = direction_pattern,
      n_planned_contrasts = nrow(rows),
      n_evaluable_contrasts = sum(evaluable),
      n_strong_evidence_contrasts = sum(strong),
      n_strong_concordant = sum(strong & concordant),
      n_strong_discordant = sum(strong & discordant),
      n_concordant = sum(concordant),
      n_discordant = sum(discordant),
      concordant_contrasts = names_for(concordant),
      discordant_contrasts = names_for(discordant),
      strong_concordant_contrasts = names_for(strong & concordant),
      strong_discordant_contrasts = names_for(strong & discordant),
      descriptive_only_contrasts = names_for(evaluable & !strong),
      unavailable_or_zero_contrasts = names_for(!evaluable),
      rna_min_padj = .pc_extreme(rows$rna_padj, min),
      rna_log2FC_min = .pc_extreme(rows$rna_log2FC, min),
      rna_log2FC_max = .pc_extreme(rows$rna_log2FC, max),
      rna_max_abs_log2FC = .pc_extreme(abs(rows$rna_log2FC), max),
      ptm_mean_change_min = .pc_extreme(rows$ptm_mean_change, min),
      ptm_mean_change_max = .pc_extreme(rows$ptm_mean_change, max),
      ptm_max_abs_mean_change = .pc_extreme(abs(rows$ptm_mean_change), max),
      ptm_min_stage_n = .pc_extreme(rows$ptm_min_stage_n, min),
      comparison_note = "Stage contrasts reuse samples; counts are not independent replication.",
      interpretation_note = paste0("Sign agreement is descriptive; nonsignificant RNA is inconclusive. ",
                                   "RNA is not enzyme activity; no causal or dominance claim."),
      stringsAsFactors = FALSE
    )
    cbind(gene_mark_map[i, , drop = FALSE], summary)
  })
  candidates <- do.call(rbind, candidates)
  # Concordance and discordance receive identical numerical evidence weight.
  # This ordering has no composite score and imposes no minimum RNA effect size.
  ordering <- order(-candidates$n_strong_evidence_contrasts,
                    -candidates$n_evaluable_contrasts,
                    candidates$rna_min_padj,
                    -candidates$rna_max_abs_log2FC,
                    -candidates$ptm_max_abs_mean_change,
                    candidates$hgnc_symbol, candidates$measured_mark,
                    na.last = TRUE)
  candidates <- candidates[ordering, , drop = FALSE]
  candidates$descriptive_rank <- seq_len(nrow(candidates))
  candidates$ranking_rule <- paste0(
    "Strong contrast count descending; evaluable contrast count descending; ",
    "minimum RNA FDR ascending; maximum absolute RNA log2FC descending; ",
    "maximum absolute PTM mean change descending; gene and mark alphabetically."
  )
  rownames(candidates) <- NULL
  list(evidence_by_contrast = evidence,
       prioritized_candidates = candidates,
       ptm_contrasts = ptm)
}
