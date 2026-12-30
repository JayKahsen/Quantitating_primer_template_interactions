
################################################################################
message("10 # SETUP")
################################################################################
script_title <- "global"
script_description <- paste(
  "Loads the local helper, packages, and repository paths for the",
  "Quantitating analysis scripts."
)

get_script_dir <- function() {
  source_files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1]
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  if (length(source_files)) return(dirname(normalizePath(tail(source_files, 1))))
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)))
  }
  getwd()
}
wd <- get_script_dir()
setwd(wd)

################################################################################
message("20 # LOAD FILES")
################################################################################
source(file.path(wd, "helperJ.R"))

################################################################################
message("30 # LIBRARIES")
################################################################################
suppressPackageStartupMessages(library(insect))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(vegan))
suppressPackageStartupMessages(library(gridExtra))

################################################################################
message("40 # PATHS")
################################################################################
data_tables_dir <- file.path(wd, "data_tables")
error_matrix_dir <- file.path(wd, "error_matrix")
dpi_value <- 300
repo_fastq_dir <- file.path(wd, "FastQ")
fallback_fastq_dir <- "C:/_Repositories/Quantitating/merged_paper_fastq_ready2work"
repo_fastq_files <- list.files(repo_fastq_dir, pattern = "\\.fastq(\\.gz)?$", full.names = TRUE)
fastq_dir <- if (length(repo_fastq_files) > 0) {
  repo_fastq_dir
} else {
  fallback_fastq_dir
}

################################################################################
message(paste("620 # FINISHED", script_title))
################################################################################
