# BIOM 5350: MCF7 dormancy, histone marks, and candidate regulators
# Keep this script in the project root (the folder cloned from GitHub).
# RStudio: open this file, choose mode below, then click Source.
# Terminal (from the project root): Rscript Run_MCF7_Project.R existing
#                                   Rscript Run_MCF7_Project.R full
#
# existing: regenerate the main figure (the display item, Figure 1), the all-32
#           histone overview, and Table S1 from the precomputed RNA tables in
#           supplementary/ and Table 8. No DE refitting. Writes to outputs/existing/.
# full:     run tximport/DESeq2, all QC and supplementary plots, then build the
#           main figure and Table S1 from those newly computed results.
#           Requires the public inputs from analysis/scripts/prepare_inputs.py
#           (see README.md). Writes to analysis/results/ and outputs/full/.
# Data are read from ~/P00_Final_Project_Data when that folder exists (CoCalc),
# otherwise from analysis/data/; see analysis/scripts/data_location.R.
#
# Analysis panel: 26 genes; 29 gene-mark mappings; four
# comparisons; genome-wide BH adjustment. A rank is not proof of causality.

mode <- "existing"  # Change to "full" only when RNA inputs are available.

# 1. Locate the extracted project ---------------------------------------------
.mcf7_source_paths <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names = FALSE)
.mcf7_cli_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
.mcf7_script_path <- if (length(.mcf7_source_paths)) tail(.mcf7_source_paths, 1) else
  if (length(.mcf7_cli_path)) .mcf7_cli_path[1] else NA_character_
.mcf7_bundle_dir <- if (!is.na(.mcf7_script_path)) dirname(normalizePath(.mcf7_script_path)) else getwd()
.mcf7_args <- commandArgs(trailingOnly = TRUE)
if (length(.mcf7_args)) mode <- .mcf7_args[1]
if (!mode %in% c("existing", "full")) stop("Choose mode 'existing' or 'full'.")
.mcf7_mode <- mode
.mcf7_needed <- c("analysis/MCF7_epigenetic_analysis.R", "analysis/config.R",
                  "analysis/scripts/data_location.R",
                  "make_main_figure.R", "export_supplementary_s1.R",
                  "analysis/data/histone/table8.xlsx")
.mcf7_missing <- .mcf7_needed[!file.exists(file.path(.mcf7_bundle_dir, .mcf7_needed))]
if (length(.mcf7_missing)) {
  stop("Missing project files: ", paste(.mcf7_missing, collapse = ", "),
       ". Run this script from the complete cloned repository.")
}

source(file.path(.mcf7_bundle_dir, "analysis", "scripts", "data_location.R"))
.mcf7_data_dir <- mcf7_data_dir()
message("Data folder: ", if (is.na(.mcf7_data_dir)) "none found; using analysis/data/ in this repository" else .mcf7_data_dir)

# 2. Select existing results or run the full analysis --------------------------
if (.mcf7_mode == "full") {
  # The analysis script reads analysis/config.R for input paths and settings.
  # It writes results/ relative to the configured output directory.
  source(file.path(.mcf7_bundle_dir, "analysis", "MCF7_epigenetic_analysis.R"))
  .mcf7_results_dir <- normalizePath(config$output_dir, mustWork = TRUE)
  # Export PCA percentages from THIS run (display metadata only).
  write.csv(data.frame(component = c("PC1", "PC2"), variance_percent = variance),
            file.path(.mcf7_results_dir, "tables", "sample_PCA_variance.csv"), row.names = FALSE)
  .mcf7_histone_file <- normalizePath(config$histone_file, mustWork = TRUE)
} else {
  .mcf7_results_dir <- file.path(.mcf7_bundle_dir, "supplementary")
  .mcf7_histone_file <- mcf7_data_path("histone/table8.xlsx",
                                       file.path(.mcf7_bundle_dir, "analysis", "data"))
}
.mcf7_output_dir <- file.path(.mcf7_bundle_dir, "outputs", .mcf7_mode)
dir.create(.mcf7_output_dir, recursive = TRUE, showWarnings = FALSE)

# 3. Export the complete regulator evidence table -----------------------------
# Join by gene, preserve repeated gene-mark relationships, and keep filtered
# genes visible. This neither fits models nor recalculates FDR.
source(file.path(.mcf7_bundle_dir, "export_supplementary_s1.R"))
export_supplementary_s1(
  results_dir = .mcf7_results_dir,
  output_file = file.path(.mcf7_output_dir, "Supplementary_Table_S1_Regulator_Evidence_and_DE.csv")
)

# 4. Produce the report figure and histone context supplement ------------------
# Panel C = individual histone measurements; D = H3K9me2 regulator RNA;
# E = H4K20me3 regulator RNA. Stars mark FDR < 0.05; no genes are selected by FDR.
# Explicit paths prevent accidental plotting of old tables after a full rerun.
.mcf7_old_paths <- getOption("mcf7.figure_paths", NULL)
options(mcf7.figure_paths = list(.mcf7_results_dir, .mcf7_output_dir, .mcf7_histone_file))
tryCatch(
  source(file.path(.mcf7_bundle_dir, "make_main_figure.R")),
  finally = options(mcf7.figure_paths = .mcf7_old_paths)
)

# 5. Record the run context ---------------------------------------------------
capture.output(sessionInfo(), file = file.path(.mcf7_output_dir, "sessionInfo.txt"))
writeLines(c(paste("Mode:", .mcf7_mode),
             paste("Data folder:", if (is.na(.mcf7_data_dir)) "analysis/data (repository copies)" else .mcf7_data_dir),
             paste("RNA result tables:", normalizePath(.mcf7_results_dir)),
             paste("Histone workbook:", normalizePath(.mcf7_histone_file)),
             "The figure compares stages across separate RNA and histone experiments.",
             "RAD23A/B are testable candidates; RNA abundance does not measure catalytic activity."),
           file.path(.mcf7_output_dir, "run_details.txt"))
message("Project outputs saved to: ", normalizePath(.mcf7_output_dir))
