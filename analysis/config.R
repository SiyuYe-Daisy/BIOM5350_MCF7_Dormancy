# The main script defines project_dir as the folder containing that script.
# Run scripts/prepare_inputs.py once to download the public inputs to data/.
# To reuse your old inputs, edit these paths; gene_panels.csv is optional.
config <- list(
  input_dir = file.path(project_dir, "data", "inputs"),
  quant_dir = file.path(project_dir, "data", "kallisto"),
  raw_tar = path.expand("~/Downloads/GSE234171_RAW.tar"),
  histone_file = file.path(project_dir, "data", "histone", "table8.xlsx"),
  curation_file = file.path(project_dir, "curation", "histone_regulators.csv"),
  output_dir = file.path(project_dir, "results"),
  fdr = 0.05,
  min_count = 10,
  min_samples = 2,
  include_disputed = FALSE
)
