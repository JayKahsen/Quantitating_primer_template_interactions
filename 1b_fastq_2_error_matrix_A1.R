################################################################################
message("10 # SETUP")
################################################################################
script_title <- "run_first_A1_error_matrix"
script_description <- paste(
  "Reads the A01 FASTQ files, quality filters them, and writes",
  "per-sample basewise error matrices into the error_matrix folder."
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

script_title <- "run_first_A1_error_matrix"
script_description <- paste(
  "Reads the A01 FASTQ files, quality filters them, and writes",
  "per-sample basewise error matrices into the error_matrix folder."
)

set_output(script_title)

################################################################################
message("20 # LOAD INPUTS")
################################################################################
adjusted_sequence_length <- aSL <- sL <- sequence_length <- 140

gBlocks <- read.csv(file.path(data_tables_dir, "gBlocks_amplicon.csv"))
ST0 <- gBlocks[, "ST0"]

file_names <- read.csv(file.path(data_tables_dir, "file_names.csv"))
file_names <- file_names[file_names$Exp == "A01", ]

################################################################################
message("30 # BUILD ERROR MATRICES")
################################################################################
for (r in seq_len(nrow(file_names))) {
  file_name <- file_names[r, "file_name"]
  file_path <- file.path(fastq_dir, file_name)
  print(file_path)
  print(paste(nrow(file_names) - r, "remaining"))

  m <- readFASTQ(file_path)
  m <- qfilter(m, minqual = 20)
  m <- dna2char(m)
  dfSeq <- as.data.frame(m)

  mSeq <- matrix(1, nrow = nrow(dfSeq), ncol = sL)
  for (i in seq_len(nrow(dfSeq))) {
    vSeq <- unlist(strsplit(as.character(dfSeq[i, ]), split = ""))
    mSeq[i, ] <- vSeq[1:sL]
  }

  error_matrix <- mSeq
  for (c in seq_len(ncol(mSeq))) {
    error_matrix[, c] <- paste0(ST0[c], mSeq[, c])
  }

  new_file_name <- gsub(".fastq", "", file_name, fixed = TRUE)
  new_file_path <- file.path(error_matrix_dir, paste0("em_", new_file_name, ".csv"))
  write.csv(error_matrix, new_file_path, row.names = FALSE)
}

################################################################################
message(paste("620 # FINISHED", script_title))
################################################################################
