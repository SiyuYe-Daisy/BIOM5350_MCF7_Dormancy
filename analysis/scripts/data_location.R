# Where the input data are read from.
#
# Search order for the data folder:
#   1. the MCF7_DATA_DIR environment variable, if set;
#   2. ~/P00_Final_Project_Data, the course data folder on CoCalc, if it exists;
#   3. none: use the small copies kept in this repository (analysis/data/).
# Inside the data folder the layout mirrors analysis/data/:
#   kallisto/  inputs/  histone/table8.xlsx  (sources/ is only used by the downloader)
# Any file or folder missing from the data folder falls back to the repository
# copy, so the report figure can always be rebuilt from the repository alone.

mcf7_data_dir <- function() {
  from_env <- Sys.getenv("MCF7_DATA_DIR", unset = "")
  if (nzchar(from_env)) {
    if (!dir.exists(path.expand(from_env))) stop("MCF7_DATA_DIR does not exist: ", from_env)
    return(normalizePath(path.expand(from_env)))
  }
  course_folder <- path.expand("~/P00_Final_Project_Data")
  if (dir.exists(course_folder)) return(normalizePath(course_folder))
  NA_character_
}

# Path to `relative` (e.g. "histone/table8.xlsx" or "kallisto") inside the data
# folder when it is there, otherwise inside the repository's analysis/data/.
mcf7_data_path <- function(relative, repo_data_dir) {
  data_dir <- mcf7_data_dir()
  if (!is.na(data_dir) && file.exists(file.path(data_dir, relative))) {
    return(file.path(data_dir, relative))
  }
  file.path(repo_data_dir, relative)
}
