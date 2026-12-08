#!/usr/bin/env Rscript
# 6_outlier_report.R
# ---------------------------------------------------------------------------
# PURPOSE
#   Unified DBSCAN outlier report for the global cohort:
#     - General Summary (total, signal, no_signal)
#     - Cluster Distribution (1, 2, 3+ clusters)
#     - Noise Tiers (0-5%, 5-10%, 10-20%, 20-50%, >50%)
#     - Outlier Frequency (0 vs >0 outliers)
#   Includes a publication-ready table (gt HTML).
#   Evaluates ALL records (without outlier filtering).
#
# INPUTS (via command-line arguments)
#   --str-catalog    STRs_analysis_dataset.tsv (global cohort)
#   --out-dir        Output directory
#
# OUTPUTS
#   unified_binary_outlier_report.csv
#   unified_technical_report.csv
#   Technical_Validation_Table.html
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(gt)
})

# ==========================================
# Parse arguments
# ==========================================
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 1 && idx < length(args)) return(args[idx + 1])
  return(default)
}

path_str_catalog <- parse_arg("--str-catalog")
out_dir          <- parse_arg("--out-dir", ".")

if (is.null(path_str_catalog)) {
  stop("Missing argument: --str-catalog")
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==========================================
# 1. Load data
# ==========================================
cat("--- Unified Outlier Report (Cohort Global) ---\n")

df_strs <- fread(path_str_catalog, header = TRUE, sep = "\t")
cat(sprintf("  STRs_analysis_dataset.tsv: %d rows\n", nrow(df_strs)))

# Rename DBSCAN columns (with _dbscan_global suffix) to short names
col_names <- names(df_strs)
if ("n_clusters_dbscan_global" %in% col_names) {
  setnames(df_strs,
           c("n_clusters_dbscan_global", "noise_ratio_dbscan_global",
             "n_outliers_dbscan_global", "outlier_samples_dbscan_global",
             "outlier_residuals_dbscan_global"),
           c("n_clusters", "noise_ratio",
             "n_outliers", "outlier_samples",
             "outlier_residuals"))
  cat("  DBSCAN columns renamed (removed _dbscan_global)\n")
}

# ==========================================
# 2. Build unified report
# ==========================================
cat("\nGenerating unified report...\n")

# A. General Summary
general_summary <- df_strs[, .(
  total_obs   = .N,
  with_signal = sum(!is.na(n_clusters) & n_clusters > 0),
  no_signal   = .N - sum(!is.na(n_clusters) & n_clusters > 0)
)]

df_general <- melt(general_summary, measure.vars = c("total_obs", "with_signal", "no_signal"),
                   variable.name = "metric", value.name = "raw_value")
df_general[, category := "General Summary"]
df_general[, percentage := round(raw_value / first(raw_value) * 100, 3)]

# B. Cluster Distribution (signal only)
signal_data <- df_strs[!is.na(n_clusters) & n_clusters > 0]

cluster_dist <- signal_data[, .N, by = n_clusters]
setnames(cluster_dist, "N", "raw_value")
cluster_dist[, metric := paste0(n_clusters, " Cluster(s)")]
cluster_dist[, category := "Cluster Distribution"]
cluster_dist[, percentage := round(raw_value / sum(raw_value) * 100, 3)]
cluster_dist <- cluster_dist[, .(category, metric, raw_value, percentage)]

# C. Noise Tiers (signal only)
noise_data <- signal_data[, .(
  metric = case_when(
    noise_ratio <= 0.05 ~ "Noise 00-05%",
    noise_ratio <= 0.10 ~ "Noise 05-10%",
    noise_ratio <= 0.20 ~ "Noise 10-20%",
    noise_ratio <= 0.50 ~ "Noise 20-50%",
    TRUE                ~ "Noise > 50%"
  )
)]

noise_tiers <- noise_data[, .N, by = metric]
setnames(noise_tiers, "N", "raw_value")
noise_tiers[, category := "Noise Tiers"]
noise_tiers[, percentage := round(raw_value / sum(raw_value) * 100, 3)]

# D. Outlier Frequency: observations at outlier-containing loci, plus the
# count of individual outlier events (a different unit). Percentages use the
# eligible observations with signal as denominator, stated in the note.
n_eligible <- nrow(signal_data)

# Observations whose locus has >=1 outlier (locus-level n_outliers replicated
# across every observation at that locus in the catalog).
outlier_freq <- signal_data[, .(
  has_outlier = ifelse(n_outliers > 0,
                       "Observations at loci containing individual outliers",
                       "Observations with no individual outlier event")
)]
outlier_counts <- outlier_freq[, .N, by = has_outlier]
setnames(outlier_counts, c("has_outlier", "N"), c("metric", "raw_value"))
outlier_counts[, category := "Outlier Frequency"]
outlier_counts[, percentage := round(raw_value / n_eligible * 100, 3)]

# Individual outlier events: split the semicolon-separated outlier_samples
# field. The field is repeated on every sample-locus row of a given STR, so
# count it ONCE per locus (unique STRs_ID), not once per observation. Each
# flag is one participant-locus event (179 events at 175 loci in this cohort).
outlier_loci <- unique(
  signal_data[n_outliers > 0 & !is.na(outlier_samples) & nzchar(outlier_samples)],
  by = "STRs_ID"
)
event_strings <- outlier_loci$outlier_samples
n_events <- if (length(event_strings) == 0) 0L else
  sum(lengths(strsplit(event_strings, ";", fixed = TRUE)))
event_row <- data.table(
  category = "Outlier Frequency",
  metric = "Individual outlier events",
  raw_value = n_events,
  percentage = round(n_events / n_eligible * 100, 3)
)
outlier_counts <- rbind(outlier_counts, event_row)

# Bind all
df_report <- rbind(df_general, cluster_dist, noise_tiers, outlier_counts)
df_report <- df_report[, .(category, metric, raw_value, percentage)]

cat("\n--- Unified Report ---\n")
print(as.data.frame(df_report))

# ==========================================
# 3. Export CSV
# ==========================================
out_csv <- file.path(out_dir, "unified_binary_outlier_report.csv")
fwrite(df_report, out_csv, sep = ";", dec = ",")
cat(sprintf("\nCSV saved to: %s\n", out_csv))

# ==========================================
# 4. Publication-ready table (gt HTML)
# ==========================================
cat("\nGenerating publication-ready table...\n")

# Friendly labels
df_friendly <- copy(df_report)
df_friendly[, metric := as.character(metric)]
df_friendly[, metric := case_when(
  metric == "total_obs"      ~ "Total Observations",
  metric == "with_signal"    ~ "Observations with Signal",
  metric == "no_signal"      ~ "Observations without Signal",
  metric == "1 Cluster(s)"   ~ "1 Cluster",
  TRUE                       ~ metric
)]
# One decimal by default; three decimals for the small-noise tiers and the
# individual outlier events, where the value would otherwise round to 0.0%.
df_friendly[, dec := ifelse(
  category == "Noise Tiers" | metric == "Individual outlier events", 3, 1)]
df_friendly[, percentage_str := paste0(
  mapply(function(v, d) sprintf(paste0("%.", d, "f"), v), percentage, dec),
  "%")]
df_friendly[, dec := NULL]

pub_gt <- df_friendly %>%
  group_by(category) %>%
  gt() %>%
  tab_header(
    title = md("**Technical Validation of DBSCAN strategy**"),
    subtitle = "DBSCAN efficiency, cluster stability, and noise metrics"
  ) %>%
  cols_label(
    metric        = "Metric",
    raw_value     = "Absolute Frequency (n)",
    percentage_str = "Relative Frequency (%)"
  ) %>%
  cols_hide(columns = percentage) %>%
  fmt_number(
    columns = c(raw_value),
    decimals = 0,
    use_seps = TRUE
  ) %>%
  tab_options(
    table.width = pct(100),
    table.font.size = px(13),
    column_labels.font.weight = "bold",
    row_group.font.weight = "bold",
    row_group.background.color = "#F9F9F9",
    table.border.top.style = "solid", table.border.top.width = px(2), table.border.top.color = "black",
    table.border.bottom.style = "solid", table.border.bottom.width = px(2), table.border.bottom.color = "black",
    heading.align = "center",
    heading.title.font.size = px(16),
    heading.subtitle.font.size = px(12),
    column_labels.border.top.style = "solid",
    column_labels.border.bottom.style = "solid",
    table_body.border.bottom.style = "solid",
    data_row.padding = px(5)
  ) %>%
  cols_align(align = "left",   columns = c(metric)) %>%
  cols_align(align = "center", columns = c(raw_value, percentage_str)) %>%
  tab_source_note(
    source_note = md("*Note: Percentages use the 396,239 eligible sample-locus observations with signal as denominator. \"Observations at loci containing individual outliers\" are all observations at the loci that carry an outlier; they are not themselves outlier calls. The 179 individual outlier events occurred at 175 distinct loci (0.045% of eligible observations). Signal detection and noise metrics are based on per-locus DBSCAN clustering parameters.*")
  )

out_gt_html <- file.path(out_dir, "Technical_Validation_Table.html")
gtsave(pub_gt, out_gt_html)
cat(sprintf("gt HTML table saved to: %s\n", out_gt_html))
write.csv(df_friendly[, .(category, metric, raw_value, percentage_str)],
          sub("\\.html$", "\\.csv", out_gt_html), row.names = FALSE)

# Save raw CSV for the report
out_report_csv <- file.path(out_dir, "unified_technical_report.csv")
fwrite(df_report, out_report_csv, sep = ";", dec = ",")
cat(sprintf("CSV exported to: %s\n", out_report_csv))

cat("\nDone.\n")
