#!/usr/bin/env Rscript
# 2_burden_tables.R
# ---------------------------------------------------------------------------
# PURPOSE
#   Builds publication-ready supplementary tables (gt HTML) from the burden
#   analysis outputs (step 1_burden_analysis.R). Four panels:
#     A - Global relative burden (Mann-Whitney)
#     B - Firth logistic regression of global relative burden
#     C - Relative burden within DEGs (global + per intervention)
#     D - Relative burden per genomic region
#   Panels report nominal P; a Benjamini-Hochberg FDR is shown for B, C and D
#   (Panel A is a single comparison, nominal only). Rows without variance in
#   both groups are shown with a blank IQR. Style matches the other
#   supplementary tables.
#
# INPUTS (via command-line arguments)
#   --results-dir   Directory with burden_*.csv (default: results)
#   --out-dir       Output directory for tables (default: <results-dir>/tables)
#
# OUTPUTS
#   burden_analysis.html   All four panels in one document
#   burden_global.html     Panel A
#   burden_firth.html      Panel B
#   burden_deg.html        Panel C
#   burden_region.html     Panel D
#   legends.md             Table legends (external, for the manuscript)
#
#   Legends are not embedded in the HTML tables.
#
# ENVIRONMENT
#   r_enrich_env (micromamba): data.table, gt
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table)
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

results_dir <- parse_arg("--results-dir", "results")
out_dir     <- parse_arg("--out-dir", file.path(results_dir, "tables"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==========================================
# Formatters / helpers
# ==========================================
fmt_pval <- function(x) {
  ifelse(is.na(x), "-",
         ifelse(x < 0.001, formatC(x, format = "e", digits = 1),
                sprintf("%.3f", x)))
}

fmt_num <- function(x, d = 3) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d))

fmt_or_ci <- function(or, lo, hi, d = 3) {
  ifelse(is.na(or), "-", sprintf("%s (%s\u2013%s)", fmt_num(or, d), fmt_num(lo, d), fmt_num(hi, d)))
}

# Significance: ** FDR < 0.05; * nominal p < 0.05 (uncorrected).
sig_stars <- function(p, p_adj) {
  ifelse(!is.na(p_adj) & p_adj < 0.05, "**",
         ifelse(!is.na(p) & p < 0.05, "*", ""))
}

# Split "median [IQR]" strings into two vectors.
split_med <- function(s) trimws(sub("\\s*\\[.*$", "", s))
split_iqr <- function(s) {
  out <- trimws(sub("^[^[]*", "", s))
  ifelse(is.na(s) | !grepl("\\[", s), "", out)
}

# Reformat a "lower-upper" IQR span to three decimals, keeping the brackets.
fmt_iqr <- function(s) {
  vapply(s, function(z) {
    if (is.na(z) || z == "" || !grepl("\\[", z)) return(z)
    inner <- gsub("\\[|\\]", "", z)
    v <- suppressWarnings(as.numeric(strsplit(inner, "-", fixed = TRUE)[[1]]))
    v <- v[!is.na(v)]
    if (length(v) < 2) return(z)
    sprintf("[%.3f-%.3f]", v[1], v[length(v)])
  }, character(1))
}

# Human-readable labels for the raw (gse, intervention) context names.
contrast_labels <- c(
  "GSE157103: COVID_ICU_vs_NonICU" = "GSE157103: COVID-19 ICU vs non-ICU",
  "GSE157103: HFD45_ajustado_ICU"  = "GSE157103: HFD-45 adjusted for ICU",
  "GSE183533: COVID_vs_CONTROL"    = "GSE183533: Fatal COVID-19 vs uninfected control",
  "GSE188847: COVID_vs_CONTROL"    = "GSE188847: COVID-19 vs uninfected control",
  "GSE188847: ICUVENT_vs_CONTROL"  = "GSE188847: COVID-19 IMV vs uninfected control"
)
label_context <- function(x) {
  out <- unname(contrast_labels[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

# Width of the IQR interval (upper - lower). 0 = no variance (proxy), NA = missing.
# Used to keep only rows with variance in both groups (script-2-only heuristic).
iqr_span <- function(iqr) {
  inner <- gsub("\\[|\\]", "", iqr)
  vapply(strsplit(inner, "-", fixed = TRUE), function(v) {
    v <- suppressWarnings(as.numeric(v))
    v <- v[!is.na(v)]
    if (length(v) >= 2) abs(v[length(v)] - v[1]) else NA_real_
  }, numeric(1))
}

read_csv_safe <- function(f) {
  if (file.exists(f)) return(fread(f))
  cat(sprintf("  [WARN] missing: %s\n", f))
  NULL
}

# Common publication style (matches the other supplementary tables).
style_gt <- function(g) {
  g %>%
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_column_labels()
    ) %>%
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_column_spanners()
    ) %>%
    tab_options(
      table.font.size = px(13),
      table.width = pct(100),
      heading.align = "center",
      heading.title.font.size = px(16),
      heading.subtitle.font.size = px(12),
      column_labels.font.weight = "bold",
      column_labels.border.top.style = "solid",
      column_labels.border.bottom.style = "solid",
      table.border.top.style = "solid",
      table.border.bottom.style = "solid",
      table_body.border.bottom.style = "solid",
      row_group.padding = px(6),
      data_row.padding = px(5)
    )
}

bold_sig <- function(g) {
  tab_style(
    g,
    style = cell_text(weight = "bold", size = px(20)),
    locations = cells_body(columns = Sig, rows = Sig != "")
  )
}

# Table legends are NOT embedded in the HTML; they are written to legends.md
# so they can be placed manually in the manuscript.
leg_A <- "Two-sided Mann\u2013Whitney U test of global relative burden between survivors and fatal cases. BH correction was applied over a family of one, leaving the nominal P unchanged."
leg_B <- "Firth penalized logistic regression of fatal COVID-19 (1) vs survivor (0) on relative burden per 1 percentage point, age per year, sex (male vs female) and PC1 per standard deviation. FDR: BH across the four non-intercept predictors. The wide CI for relative burden reflects both the small number of fatal events (n = 32) and the near-zero variance of the burden metric."
leg_C <- "Relative within-DEG burden was compared by two-sided Mann\u2013Whitney U test within each study\u2013contrast pair (gse \u00d7 intervention) and for the union of all DEG sources. \u201CNot estimable\u201D marks contexts for which the test returned no P-value. BH correction was applied across estimable contexts."
leg_D <- "Relative burden was compared per genomic region by two-sided Mann\u2013Whitney U test. \u201CNot estimable\u201D marks regions for which the test returned no P-value. N varies because not all participants had eligible STR observations in every region. BH correction was applied across estimable regions."
leg_shared <- "BH, Benjamini\u2013Hochberg; CI, confidence interval; DEG, differentially expressed gene; FDR, false discovery rate; IQR, interquartile range; OR, odds ratio; PC1, first ancestry principal component; SD, standard deviation; STR, short tandem repeat; WGS, whole-genome sequencing."
leg_sig <- "Significance: ** adjusted P < 0.05 (FDR); * nominal P < 0.05 (uncorrected). All P-values are exploratory; no association survived BH correction."

cat("--- Supplementary burden tables ---\n")

# ==========================================
# Panel A - Global relative burden (Mann-Whitney)
# ==========================================
gtA <- NULL
gmw <- read_csv_safe(file.path(results_dir, "burden_global_mw.csv"))
if (!is.null(gmw)) {
  med <- c(gmw$survivors_median_IQR[1], gmw$fatal_median_IQR[1])
  spans <- iqr_span(split_iqr(med))
  if (all(!is.na(spans) & spans > 0)) {
    pa <- data.table(
      Group = c("Survivors", "Fatal COVID-19 cases"),
      N = c(gmw$n_survivors[1], gmw$n_fatal[1]),
      Median = split_med(med),
      IQR = fmt_iqr(split_iqr(med)),
      Sig = c(sig_stars(gmw$p[1], NA_real_), ""),
      `P (nominal)` = c(fmt_pval(gmw$p[1]), "")
    )
    gtA <- pa %>%
      gt(rowname_col = "Group") %>%
      tab_header(title = md("**Global relative burden of outlier STRs between fatal cases and survivors**")) %>%
      tab_stubhead(label = "A") %>%
      tab_spanner(label = "Relative burden", columns = c(Median, IQR)) %>%
      cols_label(N = "N", Median = "Median", IQR = "IQR", Sig = "",
                 `P (nominal)` = md("*P* (nominal)")) %>%
      style_gt() %>%
      bold_sig()
  } else {
    cat("  [WARN] Panel A skipped: no variance in one group.\n")
  }
}

# ==========================================
# Panel B - Firth logistic regression
# ==========================================
gtB <- NULL
fb <- read_csv_safe(file.path(results_dir, "burden_firth.csv"))
if (!is.null(fb)) {
  p_adj <- if ("p_adj" %in% names(fb)) fb$p_adj else rep(NA_real_, nrow(fb))
  pb <- data.table(
    Predictor = fb$predictor,
    `OR (95% CI)` = fmt_or_ci(fb$OR, fb$CI_low, fb$CI_high),
    Sig = sig_stars(fb$p, p_adj),
    `P (nominal)` = fmt_pval(fb$p),
    FDR = fmt_pval(p_adj)
  )
  gtB <- pb %>%
    gt(rowname_col = "Predictor") %>%
    tab_header(title = md("**Firth logistic regression of global relative burden on COVID-19 fatality**")) %>%
    tab_stubhead(label = "B") %>%
    cols_label(`OR (95% CI)` = md("OR (95% CI)"), Sig = "",
               `P (nominal)` = md("*P* (nominal)"), FDR = "FDR") %>%
    style_gt() %>%
    bold_sig()
}

# ==========================================
# Panel C - Relative burden within DEGs
# ==========================================
gtC <- NULL
dc <- read_csv_safe(file.path(results_dir, "burden_deg_mw.csv"))
if (!is.null(dc)) {
  p_adj <- if ("p_adj" %in% names(dc)) dc$p_adj else p.adjust(dc$p, method = "BH", n = sum(!is.na(dc$p)))
  pc <- data.table(
    Context = label_context(dc$context),
    `N (survivors/fatal)` = paste0(dc$n_survivors, "/", dc$n_fatal),
    s_med = split_med(dc$survivors_median_IQR),
    s_iqr = fmt_iqr(split_iqr(dc$survivors_median_IQR)),
    f_med = split_med(dc$fatal_median_IQR),
    f_iqr = fmt_iqr(split_iqr(dc$fatal_median_IQR)),
    Sig = sig_stars(dc$p, p_adj),
    `P (nominal)` = ifelse(is.na(dc$p), "Not estimable", fmt_pval(dc$p)),
    FDR = ifelse(is.na(dc$p), "-", fmt_pval(p_adj))
  )
  # Keep all DEG contexts (incl. those without variance in a group); IQR shown blank when missing.
  gtC <- pc %>%
    gt(rowname_col = "Context") %>%
    tab_header(title = md("**Relative burden within DEGs by study and contrast**")) %>%
    tab_stubhead(label = "C") %>%
    tab_spanner(label = "Survivors", columns = c(s_med, s_iqr)) %>%
    tab_spanner(label = "Fatal COVID-19 cases", columns = c(f_med, f_iqr)) %>%
    cols_label(`N (survivors/fatal)` = "N (survivors/fatal)",
               s_med = "Median", s_iqr = "IQR", f_med = "Median", f_iqr = "IQR",
               Sig = "", `P (nominal)` = md("*P* (nominal)"), FDR = "FDR") %>%
    style_gt() %>%
    bold_sig()
}

# ==========================================
# Panel D - Relative burden per genomic region
# ==========================================
gtD <- NULL
dr <- read_csv_safe(file.path(results_dir, "burden_region_mw.csv"))
if (!is.null(dr)) {
  p_adj <- if ("p_adj" %in% names(dr)) dr$p_adj else p.adjust(dr$p, method = "BH", n = sum(!is.na(dr$p)))
  pd <- data.table(
    Region = dr$region,
    `N (survivors/fatal)` = paste0(dr$n_survivors, "/", dr$n_fatal),
    s_med = split_med(dr$survivors_median_IQR),
    s_iqr = fmt_iqr(split_iqr(dr$survivors_median_IQR)),
    f_med = split_med(dr$fatal_median_IQR),
    f_iqr = fmt_iqr(split_iqr(dr$fatal_median_IQR)),
    Sig = ifelse(dr$not_estimable, "", sig_stars(dr$p, p_adj)),
    `P (nominal)` = ifelse(dr$not_estimable, "Not estimable", fmt_pval(dr$p)),
    FDR = ifelse(dr$not_estimable, "-", fmt_pval(p_adj))
  )
  # Keep all regions (incl. those without variance in a group); IQR shown blank when missing.
  gtD <- pd %>%
    gt(rowname_col = "Region") %>%
    tab_header(title = md("**Relative burden by genomic region**")) %>%
    tab_stubhead(label = "D") %>%
    tab_spanner(label = "Survivors", columns = c(s_med, s_iqr)) %>%
    tab_spanner(label = "Fatal COVID-19 cases", columns = c(f_med, f_iqr)) %>%
    cols_label(`N (survivors/fatal)` = "N (survivors/fatal)",
               s_med = "Median", s_iqr = "IQR", f_med = "Median", f_iqr = "IQR",
               Sig = "", `P (nominal)` = md("*P* (nominal)"), FDR = "FDR") %>%
    tab_footnote(
      footnote = "N < 136/32 reflects individuals lacking STR observations in these regions.",
      locations = cells_column_labels(columns = `N (survivors/fatal)`)
    ) %>%
    style_gt() %>%
    bold_sig()
}

# ==========================================
# Save
# ==========================================
panels <- list(
  A = list(gt = gtA, file = "burden_global.html"),
  B = list(gt = gtB, file = "burden_firth.html"),
  C = list(gt = gtC, file = "burden_deg.html"),
  D = list(gt = gtD, file = "burden_region.html")
)

data_list <- list()
if (exists("pa")) data_list[["A"]] <- pa
if (exists("pb")) data_list[["B"]] <- pb
if (exists("pc")) data_list[["C"]] <- pc
if (exists("pd")) data_list[["D"]] <- pd

for (nm in names(panels)) {
  if (is.null(panels[[nm]]$gt)) next
  f <- file.path(out_dir, panels[[nm]]$file)
  gtsave(panels[[nm]]$gt, f)
  cat(sprintf("  Saved: %s\n", f))
  fx <- sub("\\.html$", "\\.csv", f)
  if (!is.null(data_list[[nm]])) write.csv(data_list[[nm]], fx, row.names = FALSE)
}

# Combined document
raw <- vapply(panels, function(p) if (is.null(p$gt)) NA_character_ else as_raw_html(p$gt), character(1))
raw <- raw[!is.na(raw)]
if (length(raw) > 0) {
  combined <- paste0(
    "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>",
    "<title>Burden analyses of outlier STRs and COVID-19 fatality</title>",
    "<style>body{background-color:white;}</style></head><body>",
    paste(raw, collapse = "\n<hr>\n"),
    "</body></html>"
  )
  f_all <- file.path(out_dir, "burden_analysis.html")
  writeLines(combined, f_all)
  cat(sprintf("  Saved: %s\n", f_all))
} else {
  cat("  [WARN] No panels generated (missing inputs).\n")
}

# Legends (external markdown, for manual placement in the manuscript)
legends_md <- c(
  "# Burden analyses \u2014 table legends",
  "",
  "## Panel A. Global relative burden of outlier STRs between fatal cases and survivors",
  leg_A,
  "",
  "## Panel B. Firth logistic regression of global relative burden on COVID-19 fatality",
  leg_B,
  "",
  "## Panel C. Relative burden within DEGs by intervention",
  leg_C,
  "",
  "## Panel D. Relative burden by genomic region",
  leg_D,
  "",
  "**Shared legend.** ",
  leg_shared,
  "",
  "**Significance.** ",
  leg_sig,
  ""
)
f_md <- file.path(out_dir, "legends.md")
writeLines(legends_md, f_md)
cat(sprintf("  Saved: %s\n", f_md))

cat("\nDone.\n")
