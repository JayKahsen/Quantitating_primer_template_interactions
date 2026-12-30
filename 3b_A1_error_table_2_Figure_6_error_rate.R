rm(list = ls())

################################################################################
message("10 # SETUP")
################################################################################
script_title <- "Figure_6_A1_error_rate"
script_description <- paste(
  "Builds the A01 regional error summaries and exports the Figure 6",
  "error-rate plot plus supporting statistical tables."
)

get_script_dir <- function() {
  source_files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1]
  }, character(1))
  source_files <- source_files[nzchar(source_files)]
  if (length(source_files)) return(dirname(normalizePath(tail(source_files, 1))))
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

script_title <- "Figure_6_A1_error_rate"
script_description <- paste(
  "Builds the A01 regional error summaries and exports the Figure 6",
  "error-rate plot plus supporting statistical tables."
)

set_output(script_title)

################################################################################
message("20 # LOAD ERROR TABLE")
################################################################################
sL <- 140
meta_data <- c("sample_name", "cName", "Exp", "PCR", "Enz", "Temp", "group", "Rpl")
categories <- c("cName", "Exp", "PCR", "Enz", "Temp")

error_table <- read.csv(file.path(data_tables_dir, "A1_error_table.csv"))

################################################################################
message("30 # POSITIONAL ERROR RATES")
################################################################################
positional_error_sums <- colSums(error_table[, (ncol(error_table) - sL + 1):ncol(error_table)])
positional_error_rate <- positional_error_sums / sum(error_table$total_reads) * 100
barplot(positional_error_rate)

primer <- 1:20
next_20 <- 21:40
next_60 <- 41:100

################################################################################
message("40 # REGIONAL ERROR TABLE")
################################################################################
primer_names <- c("primer", "next_20", "next_60")
total_error_names <- c("tErPrimer", "tErN20", "tErN60")
error_rate_names <- c("eRatePrimer", "eRateN20", "eRateN60")
table_names <- c(meta_data, "total_reads", error_rate_names, total_error_names)

regional_error_table <- data.frame(array(dim = c(nrow(error_table), length(table_names))))
colnames(regional_error_table) <- table_names

nADJ <- ncol(error_table) - sL
for (r in seq_len(nrow(error_table))) {
  for (c in seq_along(meta_data)) {
    regional_error_table[r, c] <- error_table[r, c]
  }
  regional_error_table$total_reads[r] <- error_table$total_reads[r]
  regional_error_table$tErPrimer[r] <- sum(error_table[r, primer + nADJ])
  regional_error_table$tErN20[r] <- sum(error_table[r, next_20 + nADJ])
  regional_error_table$tErN60[r] <- sum(error_table[r, next_60 + nADJ])
  regional_error_table$eRatePrimer[r] <- signif(
    regional_error_table$tErPrimer[r] / error_table$total_reads[r] / length(primer) * 100,
    2
  )
  regional_error_table$eRateN20[r] <- signif(
    regional_error_table$tErN20[r] / error_table$total_reads[r] / length(next_20) * 100,
    2
  )
  regional_error_table$eRateN60[r] <- signif(
    regional_error_table$tErN60[r] / error_table$total_reads[r] / length(next_60) * 100,
    2
  )
}

write.csv(regional_error_table, file.path(data_tables_dir, "A1_regional_error_table.csv"), row.names = FALSE)

################################################################################
message("50 # AGGREGATE SUMMARIES")
################################################################################
values <- c("total_reads", error_rate_names, total_error_names)
reduced_regional_error_table <- sAg(regional_error_table, values, categories)
write.csv(reduced_regional_error_table, file.path(output_data, "A1_regional_error_table.csv"), row.names = FALSE)

################################################################################
message("60 # FIGURE 6 PLOT")
################################################################################
df <- read.csv(file.path(data_tables_dir, "A1_regional_error_table.csv"))
df <- df[df$total_reads > 100, ]

segment_error_rate <- c("eRatePrimer", "eRateN20", "eRateN60")
segment_label <- c("primer", "n20", "n60")
cLNames <- c("segment_error_rate", "segment_label")
s <- paste0("cList=list(", pasteC(cLNames), ")")
(eval(parse(text = s)))
names(cList) <- cLNames
df <- qLong(df, cList)

set.seed(1072695)
for (r in seq_len(nrow(df))) {
  df$Jit[r] <- 1 - (jitter(1, 30))
}

common_theme <- theme(
  plot.title = element_text(hjust = 0.5, size = 12),
  plot.background = element_rect(fill = "aliceblue"),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
  strip.background = element_rect(color = "black", fill = "gray", linewidth = 1),
  strip.text = element_text(color = "black"),
  axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
)

legend_theme <- theme(
  legend.key = element_rect(fill = "lightgray"),
  legend.background = element_rect(fill = "lightgray", color = "black"),
  legend.title.align = 0.5,
  legend.position = "right"
)

df$Enz <- factor(df$Enz, levels = c("MT", "DT", "QB"))
df$PCR <- factor(df$PCR, levels = c("DePCR", "PCR"))
df$Temp <- factor(df$Temp, levels = c("55C", "45C"))
df$segment_label <- factor(df$segment_label, levels = c("primer", "n20", "n60"))

ggplot(df, aes(x = Enz, y = segment_error_rate, color = segment_label)) +
  geom_blank() +
  geom_point(aes(x = as.numeric(Enz) + Jit / 2, y = segment_error_rate), size = 1, shape = 1) +
  stat_summary(fun.data = "mean_sdl", fun.args = list(mult = 1), geom = "errorbar", width = 0.1, linewidth = 0.8) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.8, linewidth = 0.4) +
  facet_grid(Temp ~ PCR) +
  theme(axis.text.x = element_text(size = 9, face = "bold")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_color_manual(
    values = c("primer" = "goldenrod", "n20" = "forestgreen", "n60" = "dodgerblue3"),
    labels = c("primer,  bases  1-20", "next 20, bases 21-40", "next 60, bases 41-100")
  ) +
  xlab("Polymerase") +
  ylab("Average Measured Error Rate (%)") +
  labs(color = "Segment") +
  common_theme +
  legend_theme +
  ggtitle("")

ggsave(file.path(output_plot, "A1_error_rate-by_segment.png"), width = 8, height = 6)

################################################################################
message("70 # T TESTS")
################################################################################
df <- read.csv(file.path(data_tables_dir, "A1_regional_error_table.csv"))
ttest_df <- df[df$PCR == "DePCR" & df$total_reads > 100, ]

ttest_df$p_value <- 0
ttest_df$p_value2 <- 0
Enz <- unique(ttest_df$Enz)

for (e in Enz) {
  esdf <- ttest_df[ttest_df$Enz == e, ]
  result <- t.test(esdf$eRatePrimer, esdf$eRateN20)
  print(result)
  ttest_df[ttest_df$Enz == e, "p_value"] <- result$p.value
}

for (t in unique(ttest_df$Temp)) {
  for (e in Enz) {
    esdf <- ttest_df[ttest_df$Enz == e & ttest_df$Temp == t, ]
    result <- t.test(esdf$eRatePrimer, esdf$eRateN20)
    print(result)
    ttest_df[ttest_df$Enz == e & ttest_df$Temp == t, "p_value2"] <- result$p.value
  }
}

write.csv(ttest_df, file.path(data_tables_dir, "A1_ttest_primer_n20.csv"), row.names = FALSE)

values <- c("p_value", "p_value2")
aggregated_ttest_df <- sAg(ttest_df, values, categories)
write.csv(aggregated_ttest_df, file.path(output_data, "aggregated_A1_ttest_primer_n20.csv"), row.names = FALSE)

################################################################################
message(paste("620 # FINISHED", script_title))
################################################################################
