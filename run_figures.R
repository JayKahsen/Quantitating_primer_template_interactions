rm(list = ls())
get_project_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) return(dirname(normalizePath(sub("^--file=", "", arg[1]))))
  getwd()
}
project_dir <- get_project_dir()
scripts <- c(
  "2a_feature_table_2_plots.R",
  "3b_A1_error_table_2_Figure_6_error_rate.R"
)
log_dir <- file.path(project_dir, "validation", "run_logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_along(scripts)) {
  message(sprintf("[%d/%d] Starting %s", i, length(scripts), scripts[i]))
  logfile <- file.path(log_dir, paste0(i, ".log"))
  code <- system2(file.path(R.home("bin"), "Rscript.exe"), shQuote(file.path(project_dir, scripts[i])), stdout = logfile, stderr = logfile)
  if (code != 0L) stop("Failed: ", scripts[i], "; see ", logfile)
  message(sprintf("[%d/%d] Completed %s", i, length(scripts), scripts[i]))
}
message("=== ALL SELECTED FIGURE SCRIPTS COMPLETE ===")
