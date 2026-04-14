################################################################################
message("10 # SETUP")
################################################################################
script_title <- "run_second_A1_error_table"
script_description <- paste(
  "Summarizes the A01 error matrices into the per-sample",
  "A1 error table used by the Figure 6 workflow."
)

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)))
  }
  normalizePath(getwd())
}

script_dir <- get_script_dir()
source(file.path(script_dir, "_globalStuff.R"), local = TRUE)

script_title <- "run_second_A1_error_table"
script_description <- paste(
  "Summarizes the A01 error matrices into the per-sample",
  "A1 error table used by the Figure 6 workflow."
)

set_output(script_title)

################################################################################
message("20 # LOAD INPUTS")
################################################################################
adjusted_sequence_length <- aSL <- sL <- sequence_length <- 140

file_names <- read.csv(file.path(data_tables_dir, "file_names.csv"))
file_names <- file_names[file_names$Exp == "A01", ]

meta_data <- c("sample_name", "cName", "Exp", "PCR", "Enz", "Temp", "group", "Rpl")
table_names <- c(meta_data, "error_rate", "total_reads", "total_errors", 1:sL)

################################################################################
message("30 # BUILD ERROR TABLE")
################################################################################
error_table <- data.frame(array(dim = c(nrow(file_names), length(table_names))))
colnames(error_table) <- table_names

no_errors <- function(x) {
  grepl("(AA|CC|GG|TT)", x)
}

for (r in seq_len(nrow(file_names))) {
  file_name <- gsub(".fastq", "", file_names[r, "file_name"], fixed = TRUE)
  file_path <- file.path(error_matrix_dir, paste0("em_", file_name, ".csv"))
  print(file_path)
  print(paste(nrow(file_names) - r, "remaining"))

  error_matrix <- read.csv(file_path)

  for (m in meta_data) {
    error_table[r, m] <- file_names[r, m]
  }

  error_table$total_reads[r] <- nrow(error_matrix)
  error_vector <- colSums(!sapply(error_matrix, no_errors))
  error_table[r, (ncol(error_table) - (sL - 1)):ncol(error_table)] <- error_vector
  error_table$total_errors[r] <- sum(error_vector)
  error_table$error_rate[r] <- signif(
    sum(error_vector) / nrow(error_matrix) / aSL * 100,
    digits = 2
  )
}

write.csv(error_table, file.path(data_tables_dir, "A1_error_table.csv"), row.names = FALSE)

################################################################################
message(paste("620 # FINISHED", script_title))
################################################################################
