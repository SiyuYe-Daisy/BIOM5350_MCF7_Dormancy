# The main script defines project_dir as the folder containing that script.
# Input data are read from ~/P00_Final_Project_Data when that folder exists (the
# course CoCalc data folder), otherwise from analysis/data/ in this repository;
# see scripts/data_location.R. To download the public inputs, run from the
# project root: python3 analysis/scripts/prepare_inputs.py
# An optional inputs/gene_panels.csv can override the EHMT2 alternate-locus
# grouping (see METHODS.md).
source(file.path(project_dir, "scripts", "data_location.R"))
repo_data_dir <- file.path(project_dir, "data")
config <- list(
  data_dir = mcf7_data_dir(),  # NA when only the repository copies are used
  input_dir = mcf7_data_path("inputs", repo_data_dir),
  quant_dir = mcf7_data_path("kallisto", repo_data_dir),
  # Fallback only: used if the per-sample Kallisto files are absent.
  raw_tar = path.expand("~/Downloads/GSE234171_RAW.tar"),
  histone_file = mcf7_data_path("histone/table8.xlsx", repo_data_dir),
  curation_file = file.path(project_dir, "curation", "histone_regulators.csv"),
  output_dir = file.path(project_dir, "results"),
  fdr = 0.05,
  min_count = 10,
  min_samples = 2,
  include_disputed = FALSE
)
