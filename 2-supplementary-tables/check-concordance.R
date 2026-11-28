# check-concordance.R (IF) ----------------------------------------------------
# Verifies that the harmonised supplementary tables (SupplementaryTables-nov2026/)
# carry EXACTLY the same statistics as the previous exports (out/Supplementary-
# Table-S*.xlsx). Labels, column names and row order are allowed to differ; the
# VALUES must not. Method: for every numeric column present in both versions
# (after mapping renamed columns), compare the SORTED value vectors element-wise.
# Also reports row counts and columns present in only one version.

suppressPackageStartupMessages({ library(dplyr); library(readxl); library(here) })
here::i_am('2-supplementary-tables/check-concordance.R')

new_dir <- here('SupplementaryTables-nov2026')
pairs <- list(
  list(n = 2,  new = "Table_S02_Wilcoxon_CompleteCase.xlsx",            old = "out/Supplementary-Table-S2.xlsx"),
  list(n = 3,  new = "Table_S03_Wilcoxon_ComplianceComparison.xlsx",    old = "out/Supplementary-Table-S3.xlsx"),
  list(n = 4,  new = "Table_S04_Wilcoxon_InterventionGroups.xlsx",      old = "out/Supplementary-Table-S4.xlsx"),
  list(n = 5,  new = "Table_S05_Wilcoxon_PerProtocol.xlsx",             old = "out/Supplementary-Table-S5.xlsx"),
  list(n = 6,  new = "Table_S06_LMM_Model1_Time.xlsx",                  old = "out/Supplementary-Table-S6.xlsx"),
  list(n = 7,  new = "Table_S07_LMM_Model2_ComplianceInteraction.xlsx", old = "out/Supplementary-Table-S7.xlsx"),
  list(n = 8,  new = "Table_S08_LMM_Model3_SupplementInteraction.xlsx", old = "out/Supplementary-Table-S8.xlsx"),
  list(n = 9,  new = "Table_S09_LMM_Model7a_Menopause.xlsx",            old = "out/Supplementary-Table-S9.xlsx"),
  list(n = 10, new = "Table_S10_LMM_Model7b_MenopauseInteraction.xlsx", old = "out/Supplementary-Table-S10.xlsx"),
  list(n = 11, new = "Table_S11_LMM_Model4_DeltaBMI.xlsx",              old = "out/Supplementary-Table-S11.xlsx"),
  list(n = 12, new = "Table_S12_LM_Model5_BaselinePredictors_BMIChange.xlsx", old = "out/Supplementary-Table-S12.xlsx"),
  list(n = 13, new = "Table_S13_RepeatedMeasures_Correlations.xlsx",    old = "out/Supplementary-Table-S13.xlsx"),
  list(n = 14, new = "Table_S14_ImmuneAge_Coefficients.xlsx",           old = "out/Supplementary-Table-S14.xlsx"))

harmonise_old_names <- function(x) {
  x <- gsub("_adj$", "_fdr.corr", x)       # S11/S12 kept _adj in the old export
  x[x == "s1"] <- "weight"                  # S14 old column name
  # humanised stat columns (mirror humanise_stat_cols in make-supplementary-tables.R)
  x <- gsub("^p\\.value_", "p_", x)
  x <- gsub("visitId(M[246])", "\\1", x)
  x <- gsub("compliancemedium", "medium_compliance", x, fixed = TRUE)
  x <- gsub("compliancehigh", "high_compliance", x, fixed = TRUE)
  x <- gsub("interventionIdK", "group_K", x, fixed = TRUE)
  x <- gsub("mpstatrsyes", "postmenopausal", x, fixed = TRUE)
  x <- gsub("dbmi", "bmi_change", x, fixed = TRUE)
  x <- gsub(":", "_x_", x, fixed = TRUE)
  x[x == "estimate_value"] <- "estimate_baseline_feature"        # S12
  x[x == "p_value"] <- "p_baseline_feature"
  x[x == "p_value_fdr.corr"] <- "p_baseline_feature_fdr.corr"
  x
}

issues <- 0
for (p in pairs) {
  old_path <- here(p$old)
  new_path <- file.path(new_dir, p$new)
  if (!file.exists(old_path)) { cat(sprintf("S%02d: no previous export (%s) — SKIPPED (new table only)\n", p$n, p$old)); next }
  old <- readxl::read_xlsx(old_path)
  sheets <- setdiff(readxl::excel_sheets(new_path), "README")
  new <- readxl::read_xlsx(new_path, sheet = sheets[1])
  colnames(old) <- harmonise_old_names(colnames(old))

  num_old <- names(old)[sapply(old, is.numeric)]
  num_new <- names(new)[sapply(new, is.numeric)]
  shared  <- intersect(num_old, num_new)
  only_old <- setdiff(num_old, shared); only_new <- setdiff(num_new, shared)

  row_note <- if (nrow(old) == nrow(new)) sprintf("rows %d = %d", nrow(old), nrow(new))
              else sprintf("ROWS DIFFER: old %d vs new %d", nrow(old), nrow(new))

  bad_cols <- c()
  for (cl in shared) {
    a <- sort(old[[cl]], na.last = TRUE); b <- sort(new[[cl]], na.last = TRUE)
    if (length(a) != length(b)) { bad_cols <- c(bad_cols, paste0(cl, " (n)")); next }
    na_mismatch <- sum(is.na(a)) != sum(is.na(b))
    diff <- suppressWarnings(max(abs(a - b), na.rm = TRUE))
    if (na_mismatch || (is.finite(diff) && diff > 0)) bad_cols <- c(bad_cols, sprintf("%s (max|d|=%.3g)", cl, diff))
  }

  status <- if (length(bad_cols) == 0 && nrow(old) == nrow(new)) "CONCORDANT" else "CHECK"
  if (status != "CONCORDANT") issues <- issues + 1
  cat(sprintf("S%02d: %-10s %s; %d shared numeric cols%s%s%s\n",
              p$n, status, row_note, length(shared),
              if (length(bad_cols)) paste0("; VALUE DIFFS: ", paste(bad_cols, collapse = ", ")) else "",
              if (length(only_old)) paste0("; only-old cols: ", paste(only_old, collapse = ", ")) else "",
              if (length(only_new)) paste0("; only-new cols: ", paste(only_new, collapse = ", ")) else ""))
}
cat(sprintf("\n%s\n", if (issues == 0) "All comparable tables fully concordant."
                      else paste(issues, "table(s) need review (see CHECK lines).")))
