# Optional setup for a local R installation. Run once from the project root:
#   Rscript analysis/scripts/install_packages.R
# Installs only missing packages (CRAN, then Bioconductor). ragg gives consistent PNG text.
cran <- c("ggplot2", "readxl", "patchwork", "scales", "ragg", "BiocManager")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
bioc <- c("tximport", "DESeq2")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
