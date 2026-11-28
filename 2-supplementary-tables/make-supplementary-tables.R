# make-supplementary-tables.R (IF paper) -------------------------------------
# Single source of truth for Supplementary Tables S2-S14 (Nov 2026 harmonisation).
# Mirrors atlas-resource/2-supplementary-tables/make-supplementary-tables.R and the
# shared conventions in ../harmonisation/CONVENTIONS.md (§3: titles, schema, README).
#
# ST1 (participant characteristics) remains the gtsummary table from tab1.qmd.
#
# What this script does, per table:
#   - reads the SAME saved analysis objects the old eval=F export chunks used
#     (out/wilcoxon-tests.Rdata, out/out_lmm_factor.Rdata, out/outPerm*.Rdata,
#      out/predict_dbmi_baseline_all.Rdata, out/rmcorr_full.Rdata,
#      out/ImmAge_gen_coef.Rdata) — statistics are NOT recomputed;
#   - applies the same relabelling the old renameVars*/prepareLME exports did,
#     but KEEPS the analysis key as `variable_name` (machine readability);
#   - normalises microbiome display labels to the harmonised vocabulary
#     ("Gut/Oral microbiome: ASVs/families"; transform stated in the legend,
#      never in the name) and renames `group` -> `fdr_group`;
#   - writes one workbook per table with a README sheet (title, legend,
#     column dictionary) to SupplementaryTables-nov2026/;
#   - writes 00-Titles-and-Legends.md for pasting into the SI document.
#
# Rerun:  Rscript 2-supplementary-tables/make-supplementary-tables.R   (repo root)
# The old per-table export chunks in helper-wilcoxon-tests.qmd / helper-lmm.qmd /
# st11-deltaBMI.qmd / helper-bmi.qmd / st13.qmd / st14.qmd are superseded by this
# script (out/Supplementary-Table-S*.xlsx remain the Mar 2026 submission files).

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(here)
  library(writexl)
  library(tibble)
  library(purrr)
})
here::i_am('2-supplementary-tables/make-supplementary-tables.R')
source(here('src/FDRcorr.R'))
source(here('src/appendPermutationPval.R'))

out_dir <- here('SupplementaryTables-nov2026')
dir.create(out_dir, showWarnings = FALSE)

# -- shared helpers (same pattern as the atlas builder) ------------------------

titles_log <- list()

write_table <- function(number, slug, title, legend, sheets, dict) {
  readme <- dplyr::bind_rows(
    tibble::tibble(column = c("Table", "Title", "Legend", "Generated", ""),
                   description = c(paste0("Supplementary Table ", number), title, legend,
                                   format(Sys.time(), "%Y-%m-%d"), "")),
    tibble::tibble(column = "— Column dictionary —", description = ""),
    dict
  )
  path <- file.path(out_dir, sprintf("Table_S%02d_%s.xlsx", number, slug))
  sheets <- lapply(sheets, fix_labels)
  writexl::write_xlsx(c(list(README = readme), sheets), path = path)
  titles_log[[length(titles_log) + 1]] <<- list(number = number, title = title, legend = legend)
  cat(sprintf("Table S%02d -> %s (%s)\n", number, basename(path),
              paste(names(sheets), sapply(sheets, nrow), collapse = ", ")))
}

# Display labels that the atlas dictionary (src/vars.Rdata, not edited here) leaves as codes or with typos.
# Applied to the display columns only; analysis keys (variable_name, measure1/2) stay as they are.
display_fix <- c("ImmAge_gen" = "ImmuneAge",
                 "ImmAge_gen_adj" = "ImmuneAge (age-adjusted)",
                 "HLA_DR+ T helper cells" = "HLA-DR+ T helper cells")
fix_labels <- function(df) {
  for (cl in intersect(c("variable", "label1", "label2"), names(df))) {
    hit <- df[[cl]] %in% names(display_fix)
    df[[cl]][hit] <- unname(display_fix[df[[cl]][hit]])
  }
  df
}

dict <- function(...) { x <- c(...); tibble::tibble(column = names(x), description = unname(x)) }

# Harmonised display vocabulary (harmonisation/CONVENTIONS.md §1b):
# community-anchored microbiome layers; transform NEVER in the label.
layer_display_map <- c(
  "Stool microbiome: ASVs"          = "Gut microbiome: ASVs",
  "Stool microbiome: ASVs_clr"      = "Gut microbiome: ASVs",
  "Stool microbiome: ASVs: clr"     = "Gut microbiome: ASVs",
  "Stool microbiome: families"      = "Gut microbiome: families",
  "Stool microbiome: families_clr"  = "Gut microbiome: families",
  "Stool microbiome: families: clr" = "Gut microbiome: families",
  "Saliva microbiome: ASVs"         = "Oral microbiome: ASVs",
  "Saliva microbiome: ASVs_clr"     = "Oral microbiome: ASVs",
  "Saliva microbiome: ASVs: clr"    = "Oral microbiome: ASVs",
  "Saliva microbiome: families"     = "Oral microbiome: families",
  "Saliva microbiome: families_clr" = "Oral microbiome: families",
  "Saliva microbiome: families: clr"= "Oral microbiome: families")

normalise_layers <- function(df, cols) {
  for (cl in intersect(cols, colnames(df)))
    df[[cl]] <- dplyr::coalesce(unname(layer_display_map[as.character(df[[cl]])]),
                                as.character(df[[cl]]))
  df
}

# FDR strata (old `group` column): harmonise the microbiome wording, keep the rest
group_display_map <- c(
  "saliva microbiome asv clr"   = "oral microbiome ASVs (CLR)",
  "saliva microbiome asv"       = "oral microbiome ASVs",
  "saliva microbiome family"    = "oral microbiome families",
  "stool microbiome asv clr"    = "gut microbiome ASVs (CLR)",
  "stool microbiome asv"        = "gut microbiome ASVs",
  "stool microbiome family"     = "gut microbiome families")
recode_groups <- function(x) dplyr::coalesce(unname(group_display_map[as.character(x)]),
                                             as.character(x))

# Humanised statistic column names (atlas snake_case style): raw lmer coefficient
# terms -> readable names; the code terms are stated in each column dictionary.
humanise_stat_cols <- function(df) {
  nm <- colnames(df)
  nm <- gsub("^p\\.value_", "p_", nm)
  nm <- gsub("visitId(M[246])", "\\1", nm)
  nm <- gsub("compliancemedium", "medium_compliance", nm, fixed = TRUE)
  nm <- gsub("compliancehigh", "high_compliance", nm, fixed = TRUE)
  nm <- gsub("interventionIdK", "group_K", nm, fixed = TRUE)
  nm <- gsub("mpstatrsyes", "postmenopausal", nm, fixed = TRUE)
  nm <- gsub("dbmi", "bmi_change", nm, fixed = TRUE)
  nm <- gsub(":", "_x_", nm, fixed = TRUE)
  colnames(df) <- nm
  df
}

assert_harmonised <- function(df, cols) {
  for (cl in intersect(cols, colnames(df))) {
    bad <- grepl("Stool microbiome|Saliva microbiome|[Ff]aecal|[Ff]ecal|VO2max|LHD|maximum H[FR]",
                 df[[cl]])
    if (any(bad, na.rm = TRUE))
      stop("Unharmonised display label in '", cl, "': ",
           paste(unique(df[[cl]][which(bad)])[1:3], collapse = "; "))
  }
  invisible(df)
}

# Shared legend fragments (CONVENTIONS.md §3 boilerplate)
leg_dict   <- "Data-layer and variable labels follow the Tirol Lifestyle Atlas variable dictionary (Table S2 of the atlas resource paper)."
leg_trans  <- "Microbiome ASV-level features are CLR-transformed; microbiome family-level features are relative abundances (TSS); metabolome features are TSS-normalised."
leg_fdr    <- "P values are FDR-adjusted (Benjamini-Hochberg) within the stratum given in fdr_group (columns *_fdr.corr)."
# Cut-offs follow the stored colData labels: low max comprate 69.6, medium 71.8-84.5, high >= 85 (checked 2026-11-28)
leg_comp   <- "Compliance groups: high (>= 85%), medium (70-84.9%), low (< 70%) of the prescribed intervention."
leg_models <- "Model numbering follows the main manuscript (Methods, Table 2): Model 1 (time model) = value ~ visit + age at consent + BMI at consent + (1|participant); Model 2 (compliance model) = Model 1 plus visit x compliance interaction; Model 3 (supplement model) = Model 1 plus visit x intervention-group (I vs K) interaction, restricted to highly compliant individuals; Model 4 (∆BMI-adjusted model) = Model 2 plus six-month BMI change (dbmi) as a covariate. Mixed-effects models were fitted on all available data, including interim measurements from participants who later discontinued; Model 3 is restricted to highly compliant individuals, and Model 4 includes only participants with BMI available at baseline and month 6 (n=94), as the dbmi covariate requires the month-6 measurement."

# Common column dictionary fragments
dict_core <- c(
  assay = "Data layer of the feature (Tirol Lifestyle Atlas vocabulary, e.g. 'Gut microbiome: ASVs')",
  fdr_group = "Stratum within which FDR correction was applied",
  variable_name = "Analysis key of the feature (verbatim dataset identifier)",
  variable = "Display label of the feature")

# -- variable dictionary (as used by the old renameVars* helpers) ---------------
load(here("src/vars.Rdata"))
vars0 <- vars |>
  dplyr::mutate(label = ifelse(!is.na(`second name`), `second name`, label))

vars_w <- vars0 |>
  dplyr::select(x, label, assay, assay2) |>
  dplyr::filter(x != 'ImmAge_gen_adj') |>
  dplyr::filter(!grepl("ASVs$|families_clr", assay)) |>
  dplyr::mutate(assay = ifelse(grepl("_clr", assay), gsub("ASVs_clr", "ASVs: clr", assay), assay))

vars_l <- vars0 |>
  dplyr::select(x, label, assay, assay2) |>
  dplyr::filter(!grepl("ASVs$|families_clr", assay))

# =============================================================================
# S2-S5 — Wilcoxon tables (from out/wilcoxon-tests.Rdata; FDR + group baked in)

load(here("out/wilcoxon-tests.Rdata"))

fmt_wilcoxon <- function(df) {
  df |>
    dplyr::filter(!grepl("ImmAge_gen_adj", x)) |>
    dplyr::inner_join(vars_w, by = c('x', 'assay')) |>
    dplyr::mutate(variable = ifelse(!is.na(label), label, x),
                  assay = ifelse(!is.na(assay2), assay2, assay)) |>
    dplyr::rename(variable_name = x) |>
    dplyr::select(-dplyr::any_of(c("label", "assay2", "population name", "name",
                                   "fixable viability dye and antibodies α-", "staining",
                                   "type", "antibodies", "targets", "main_analysis"))) |>
    dplyr::mutate(dplyr::across(dplyr::contains(c("p_M2", "p_M4", "p_M6", "sd_")) &
                                  where(is.numeric), ~ signif(., digits = 4))) |>
    normalise_layers("assay") |>
    dplyr::mutate(fdr_group = recode_groups(group)) |>
    dplyr::select(-group) |>
    dplyr::arrange(assay, dplyr::pick(dplyr::any_of("p_M6"))) |>
    dplyr::relocate(assay, fdr_group, variable_name, variable) |>
    dplyr::rename_with(~ gsub("_adj", "_fdr.corr", .x), dplyr::contains("_adj")) |>
    assert_harmonised(c("assay", "variable"))
}

dict_wilcoxon_paired <- dict(
  dict_core,
  mean_baseline = "Mean at baseline (M0)", sd_baseline = "SD at baseline",
  # wilcoxon_tests() reports mean/SD of the CHANGE from baseline here (BMI M2 = -0.97), not visit means
  `M2 / M4 / M6` = "Mean change from baseline at months 2 / 4 / 6",
  `sd_M2 / sd_M4 / sd_M6` = "SD of the change from baseline at months 2 / 4 / 6",
  `p_M2 / p_M4 / p_M6` = "Paired two-sided Wilcoxon P value, visit vs baseline",
  `p_*_fdr.corr` = "FDR-adjusted P value (within fdr_group)")

write_table(2, "Wilcoxon_CompleteCase",
  "Complete case analysis comparing baseline values to months 2, 4, and 6 (paired two-sided Wilcoxon test) in individuals who completed the study.",
  paste("Paired two-sided Wilcoxon tests of each follow-up visit against baseline, in all completers of the intermittent fasting arm.",
        leg_fdr, leg_trans, leg_dict),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["overall"]])),
  dict = dict_wilcoxon_paired)

write_table(3, "Wilcoxon_ComplianceComparison",
  "Comparison of changes from baseline in the high versus low compliance group (unpaired two-sided Wilcoxon test at months 2, 4, and 6) in individuals who completed the study.",
  # src/wilcoxon_tests.R tests high vs LOW only; medium-group means are reported but not tested
  paste("Unpaired two-sided Wilcoxon tests of change from baseline, high vs low compliance (the medium compliance group was not included in this test; its mean changes are shown for reference).",
        leg_comp, leg_fdr, leg_trans, leg_dict),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["compliance comparison"]])),
  dict = dict(
    dict_core,
    `M2_low / M2_medium / M2_high (etc.)` = "Mean change from baseline at the visit, per compliance group",
    `sd_*` = "SD of the change", `p_M2 / p_M4 / p_M6` = "Unpaired two-sided Wilcoxon P value, high vs low compliance",
    `p_*_fdr.corr` = "FDR-adjusted P value (within fdr_group)"))

write_table(4, "Wilcoxon_InterventionGroups",
  "Comparison of changes from baseline in the I versus K study arm, within highly compliant individuals (unpaired two-sided Wilcoxon test at months 2, 4, and 6).",
  paste("Unpaired two-sided Wilcoxon tests of change from baseline, intervention group I (intermittent fasting) vs K (intermittent fasting + MCT supplement), restricted to highly compliant individuals.",
        leg_comp, leg_fdr, leg_trans, leg_dict),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["I versus K"]])),
  dict = dict(
    dict_core,
    `M2_I / M2_K (etc.)` = "Mean change from baseline at the visit, per intervention group",
    `sd_*` = "SD of the change", `p_M2 / p_M4 / p_M6` = "Unpaired two-sided Wilcoxon P value",
    `p_*_fdr.corr` = "FDR-adjusted P value (within fdr_group)"))

write_table(5, "Wilcoxon_PerProtocol",
  "Per-protocol analysis comparing baseline values to months 2, 4, and 6 (paired two-sided Wilcoxon test) in highly compliant individuals who completed the study.",
  paste("Paired two-sided Wilcoxon tests of each follow-up visit against baseline, restricted to highly compliant individuals.",
        leg_comp, leg_fdr, leg_trans, leg_dict),
  sheets = list(wilcoxon = fmt_wilcoxon(wilcoxon_tests[["high compliance only"]])),
  dict = dict_wilcoxon_paired)

# =============================================================================
# S6-S10 — Linear mixed-effects models (out/out_lmm_factor.Rdata; FDR/perm at export)

load(here('out/out_lmm_factor.Rdata'))
keep <- c('Minimal model', 'Basic model with BMI', 'Intervention (higher compliance)',
          'Menopause general', 'Menopause interaction')
lmm <- out_lmm[keep]
lmm <- lapply(lmm, FDRcorr)
lmm <- lapply(lmm, function(i) tidyr::unite(i, col = "x", assay:x, sep = "_"))

# permutation comparison (as in src/prepareLME.R)
vars_perm <- vars |>
  dplyr::filter(!grepl("ASVs$|families_clr", assay)) |>
  dplyr::mutate(x = paste0(assay, "_", x))
load(here("out/outPermMinimal.Rdata"))
load(here("out/outPerm.Rdata"))
load(here("out/outPermIntervention.Rdata"))
# FDRcorr() renames '_clr_' -> ': clr_' in the keys of lmm; use the same form for the
# permutation keys, otherwise no ASV (CLR) feature matches and its perm columns are NA
clr_key <- function(x) gsub("_clr_", ": clr_", x)
perm_vars <- clr_key(vars_perm$x)
missing_keys <- setdiff(perm_vars, lmm$`Minimal model`$x)   # features without an LMM fit
if (length(missing_keys)) message("No LMM fit (no permutation P): ", paste(missing_keys, collapse = ", "))
stopifnot(sum(grepl(": clr_ASV", perm_vars) & perm_vars %in% lmm$`Minimal model`$x) > 1000)  # ASV keys must match
cat("Appending permutation P values (minimal/basic/intervention) ...\n")
lmm$`Minimal model` <- appendPermutationComparisonPval_OutPut(
  observed = lmm$`Minimal model`, random = dplyr::mutate(outPermMinimal, x = clr_key(x)), variables = perm_vars)
lmm$`Basic model with BMI` <- appendPermutationComparisonPval_OutPut(
  observed = lmm$`Basic model with BMI`, random = dplyr::mutate(outPerm, x = clr_key(x)), variables = perm_vars)
lmm$`Intervention (higher compliance)` <- appendPermutationComparisonPval_OutPut(
  observed = lmm$`Intervention (higher compliance)`, random = dplyr::mutate(outPermIntervent, x = clr_key(x)), variables = perm_vars) |>
  # Model 3 permutation re-assigns I/K labels, which leaves visit main effects intact:
  # only the visit x group interaction has a valid permutation P value
  dplyr::select(-dplyr::matches("^p\\.value_visitIdM[246]_perm$"))

fmt_lmm <- function(df) {
  df |>
    tidyr::separate('x', "_", into = c("assay", "x"), extra = "merge") |>
    dplyr::select(-dplyr::starts_with("std.error_")) |>
    dplyr::left_join(dplyr::select(vars_l, assay, assay2, label, x), by = c('x', 'assay')) |>
    dplyr::mutate(variable = ifelse(!is.na(label), label, x),
                  assay = ifelse(!is.na(assay2), assay2, assay)) |>
    dplyr::rename(variable_name = x) |>
    dplyr::select(-dplyr::any_of(c("label", "assay2"))) |>
    dplyr::mutate(dplyr::across(!dplyr::contains(c("variable", "assay", "group")) &
                                  where(is.numeric), ~ signif(., digits = 4))) |>
    dplyr::distinct() |>
    dplyr::filter(!group %in% c("urine metabolome clr", "saliva metabolome clr",
                                "stool microbiome asv", "saliva microbiome asv",
                                "saliva microbiome family clr", "stool microbiome family clr")) |>
    normalise_layers("assay") |>
    dplyr::mutate(fdr_group = recode_groups(group)) |>
    dplyr::select(-group) |>
    dplyr::arrange(assay) |>
    dplyr::relocate(assay, fdr_group, variable_name, variable) |>
    dplyr::rename_with(~ gsub("_adj", "_fdr.corr", .x), dplyr::contains("_adj")) |>
    humanise_stat_cols() |>
    assert_harmonised(c("assay", "variable"))
}

dict_lmm <- function(extra = c()) dict(
  dict_core,
  `estimate_M2/M4/M6` = "Fixed-effect estimate of the visit (reference: baseline M0; code term visitIdM*)",
  `estimate_age_at_consent / estimate_bmi_at_consent` = "Covariate estimates",
  `p_*` = "P value of the fixed effect",
  `p_*_fdr.corr` = "FDR-adjusted P value (within fdr_group)",
  extra)
dict_perm <- c(`*_perm` = "Empirical P value of the corresponding visit (or visit x compliance) term from permutation testing, shuffling visit labels within participants (see Methods)")
dict_perm_int <- c(`p_M*_x_group_K_perm` = "Empirical P value of the visit x group interaction from permutation testing, randomly re-assigning intervention-group labels to participants (see Methods)")

write_table(6, "LMM_Model1_Time",
  "Linear mixed-effects analysis of the effect of time (Model 1, time model) comparing baseline values to months 2, 4, and 6, adjusting for age and BMI at consent, fitted on all available data from all participants, including interim measurements from participants who later discontinued.",
  paste("Model 1 (time model): value ~ visit + age at consent + BMI at consent + (1|participant), fitted on normalised values.",
        leg_models, leg_fdr, leg_trans, leg_dict),
  sheets = list(lmm = fmt_lmm(lmm$`Minimal model`)),
  dict = dict_lmm(dict_perm))

write_table(7, "LMM_Model2_ComplianceInteraction",
  "Linear mixed-effects analysis of the interaction of time and compliance (Model 2, compliance model), adjusting for age and BMI at consent, fitted on all available data from all participants, including interim measurements from participants who later discontinued.",
  paste("Model 2 (compliance model): Model 1 plus visit x compliance interaction (reference: low compliance).",
        leg_comp, leg_models, leg_fdr, leg_trans, leg_dict),
  sheets = list(lmm = fmt_lmm(lmm$`Basic model with BMI`)),
  dict = dict_lmm(c(
    `estimate_medium/high_compliance / estimate_M*_x_*_compliance` = "Compliance main effects and visit x compliance interactions (code terms compliancemedium/compliancehigh, visitIdM*:compliance*)",
    dict_perm)))

write_table(8, "LMM_Model3_SupplementInteraction",
  "Linear mixed-effects analysis of the interaction between time and study group (I versus K; Model 3, supplement model) in highly compliant individuals (months 2, 4, and 6).",
  paste("Model 3 (supplement model): Model 1 plus visit x intervention-group interaction (reference: group I), restricted to highly compliant individuals.",
        "Permutation P values for the interaction terms were obtained by randomly re-assigning intervention-group labels to participants (100 permutations).",
        leg_models, leg_fdr, leg_trans, leg_dict),
  sheets = list(lmm = fmt_lmm(lmm$`Intervention (higher compliance)`)),
  dict = dict_lmm(c(
    `estimate_group_K / estimate_M*_x_group_K` = "Intervention-group main effect and visit x group interactions (K vs I; code terms interventionIdK, visitIdM*:interventionIdK)",
    dict_perm_int)))

write_table(9, "LMM_Model7a_Menopause",
  "Association of menopausal status with feature levels in highly compliant individuals (Model 7a, menopause model).",
  paste("Model 7a (menopause model): Model 1 plus menopausal status and intervention group as fixed effects, restricted to highly compliant individuals.",
        leg_fdr, leg_trans, leg_dict),
  sheets = list(lmm = fmt_lmm(lmm$`Menopause general`)),
  dict = dict_lmm(c(`estimate_postmenopausal` = "Postmenopausal (vs premenopausal) main effect (code term mpstatrsyes)",
                    `estimate_group_K` = "Intervention-group covariate (K vs I; code term interventionIdK)")))

write_table(10, "LMM_Model7b_MenopauseInteraction",
  "Modulation of intervention effects by menopausal status (Model 7b, menopause interaction model) in highly compliant individuals.",
  paste("Model 7b (menopause interaction model): the model of Table S9 plus visit x menopausal-status interaction terms.",
        leg_fdr, leg_trans, leg_dict),
  sheets = list(lmm = fmt_lmm(lmm$`Menopause interaction`)),
  dict = dict_lmm(c(`estimate_M*_x_postmenopausal` = "Visit x menopausal-status interaction terms (code term visitIdM*:mpstatrsyes)",
                    `estimate_postmenopausal` = "Postmenopausal (vs premenopausal) main effect (code term mpstatrsyes)",
                    `estimate_group_K` = "Intervention-group covariate (K vs I; code term interventionIdK)")))

# =============================================================================
# S11 — delta-BMI covariate model (replicates st11-deltaBMI.qmd export)

vars11 <- vars |>
  dplyr::filter(!assay %in% c("Stool microbiome: ASVs", "Saliva microbiome: ASVs",
                              "Stool microbiome: families_clr", "Saliva microbiome: families_clr")) |>
  dplyr::filter(x != 'ImmAge_gen_adj') |>
  dplyr::mutate(label = ifelse(!is.na(`second name`), `second name`, label),
                new = paste0(assay, "_", x))
s11_raw <- out_lmm$`Basic model with BMI and BMI change` |>
  dplyr::filter(x %in% vars11$new) |>
  FDRcorr()
s11 <- s11_raw |>
  dplyr::select(-dplyr::starts_with("std.error_")) |>
  dplyr::left_join(dplyr::select(vars11, assay, assay2, label, x), by = c('x', 'assay')) |>
  dplyr::mutate(variable = ifelse(!is.na(label), label, x),
                assay = ifelse(!is.na(assay2), assay2, assay)) |>
  dplyr::rename(variable_name = x) |>
  dplyr::select(-dplyr::any_of(c("label", "assay2"))) |>
  dplyr::mutate(dplyr::across(!dplyr::contains(c("variable", "assay", "group")) &
                                where(is.numeric), ~ signif(., digits = 4))) |>
  dplyr::distinct() |>
  normalise_layers("assay") |>
  dplyr::mutate(fdr_group = recode_groups(group)) |>
  dplyr::arrange(assay) |>
  dplyr::select(assay, fdr_group, variable_name, variable, dplyr::contains("dbmi")) |>
  dplyr::rename_with(~ gsub("_adj", "_fdr.corr", .x), dplyr::contains("_adj")) |>
  humanise_stat_cols() |>
  assert_harmonised(c("assay", "variable"))

write_table(11, "LMM_Model4_DeltaBMI",
  "Modulation of changes by change in BMI (Model 4, ∆BMI-adjusted model).",
  paste("Model 4 (∆BMI-adjusted model): Model 2 (compliance model) plus change in BMI (dbmi) as an additional fixed effect; the table reports the BMI-change term.",
        leg_models, leg_fdr, leg_trans, leg_dict),
  sheets = list(lmm = s11),
  dict = dict(
    dict_core,
    estimate_bmi_change = "Fixed-effect estimate of six-month BMI change (code term dbmi)",
    p_bmi_change = "P value of the BMI-change term",
    `p_bmi_change_fdr.corr` = "FDR-adjusted P value (within fdr_group)"))

# =============================================================================
# S12 — baseline features vs BMI change (replicates helper-bmi.qmd export)

load(here("out/predict_dbmi_baseline_all.Rdata"))  # object: df
df2 <- df |> tidyr::separate(x, "_", into = c('assay', 'var'), extra = 'merge')
df2 <- FDRcorr(df2)   # as in helper-bmi.qmd
s12 <- df2 |>
  dplyr::left_join(dplyr::select(vars0, x, assay, assay2, label),
                   by = c('var' = 'x', 'assay' = 'assay')) |>
  dplyr::mutate(variable = ifelse(!is.na(label), label, var),
                assay = ifelse(!is.na(assay2), assay2, assay)) |>
  dplyr::rename(variable_name = var) |>
  dplyr::select(-dplyr::any_of(c("label", "assay2"))) |>
  dplyr::select(-dplyr::contains(c("Intercept", "std.error"))) |>
  normalise_layers("assay") |>
  dplyr::mutate(fdr_group = recode_groups(group)) |>
  dplyr::select(assay, fdr_group, variable_name, variable,
                estimate_value, p.value_value, p.value_value_adj) |>
  dplyr::rename(estimate_baseline_feature = estimate_value,
                p_baseline_feature = p.value_value,
                p_baseline_feature_fdr.corr = p.value_value_adj) |>
  dplyr::arrange(assay) |>
  assert_harmonised(c("assay", "variable"))

write_table(12, "LM_Model5_BaselinePredictors_BMIChange",
  "Association of baseline features with change in BMI over the intervention (Model 5, baseline-predictor model).",
  paste("Model 5 (baseline-predictor model): per-feature linear regression of six-month BMI change on the baseline feature value (dbmi ~ baseline feature + age at consent + BMI at consent + intervention group + compliance rate); where the feature is baseline BMI itself, BMI at consent is omitted from the adjustment set to avoid collinearity. As dbmi requires the month-6 measurement, only participants with BMI available at baseline and month 6 (n=94) are included.",
        "ASV-level microbiome values are CLR-transformed.", leg_fdr, leg_dict),
  sheets = list(regression = s12),
  dict = dict(
    dict_core,
    estimate_baseline_feature = "Estimate of the baseline feature value term (code term value)",
    p_baseline_feature = "P value of the feature term",
    `p_baseline_feature_fdr.corr` = "FDR-adjusted P value (within fdr_group)"))

# =============================================================================
# S13 — repeated measures correlations (labels baked into out/rmcorr_full.Rdata)

load(here("out/rmcorr_full.Rdata"))
s13 <- corr |>
  dplyr::arrange(padj_v2) |>
  dplyr::filter(padj_v2 < 0.05) |>
  normalise_layers(c("assay_lab1", "assay_lab2")) |>
  assert_harmonised(c("assay_lab1", "assay_lab2"))

write_table(13, "RepeatedMeasures_Correlations",
  "Repeated measures correlations between features across visits (FDR-adjusted P values <0.05).",
  # describes the filters in helper-rmcorr.qmd (corr object): cross-layer pairs only,
  # padj_v2 < 0.05, sign(raw r) == sign(change r), ImmuneAge-cytometry pairs dropped
  paste("Repeated measures correlation (rmcorr) between pairs of features from different data layers,",
        "across up to four visits per participant, computed on raw values and on change from baseline.",
        "Only pairs with FDR-adjusted P < 0.05 (padj_v2; Benjamini-Hochberg across all correlations of the first feature)",
        "and the same direction of correlation in both analyses are included.",
        "Correlations between ImmuneAge and the flow cytometry populations from which it is derived are excluded.",
        "Microbiome features are family-level relative abundances; metabolome features are TSS-normalised.",
        leg_dict),
  sheets = list(rmcorr = s13),
  dict = dict(
    assay_lab1 = "Data layer of feature 1 (display label)", label1 = "Feature 1",
    assay_lab2 = "Data layer of feature 2 (display label)", label2 = "Feature 2",
    r = "Repeated measures correlation coefficient", p = "Nominal P value",
    df = "Error degrees of freedom",
    `ci_lo / ci_hi / ci_lvl` = "Confidence interval bounds and level",
    `padj / padj_v2` = "FDR-adjusted P values, Benjamini-Hochberg across all correlations of feature 1 (padj_v2, used for selection, excludes the feature's correlation with itself)",
    `assay1 / measure1 / assay2 / measure2` = "Raw dataset keys of the two features (machine readability)",
    `*.change` = "Same statistics computed on change-from-baseline values"))

# =============================================================================
# S14 — ImmuneAge coefficients (replicates st14.qmd)

load(here("out/ImmAge_gen_coef.Rdata"))
s14 <- ImmAge_gen_coef |>
  dplyr::left_join(vars, by = c("name" = 'x')) |>
  dplyr::select(assay, variable_name = name, variable = label, weight = s1, antibodies) |>
  normalise_layers("assay")

write_table(14, "ImmuneAge_Coefficients",
  "ImmuneAge coefficients.",
  paste("Lasso coefficients of the ImmuneAge model (see Methods). Only populations with non-zero coefficients are listed.", leg_dict),
  sheets = list(coefficients = s14),
  dict = dict(
    assay = "Data layer of the immune feature",
    variable_name = "Analysis key of the feature",
    variable = "Display label of the feature",
    weight = "Model coefficient",
    antibodies = "Antibodies used for the flow cytometry population"))

# =============================================================================
# Titles/legends overview for the SI document

titles_md <- c(
  "# IF paper — Supplementary Table titles and legends (harmonised, Nov 2026)",
  "",
  "Generated by 2-supplementary-tables/make-supplementary-tables.R. ST1 (participant",
  "characteristics, tab1.qmd) keeps its existing title:",
  "'Participant characteristics of individuals included in the study at baseline, by intervention group.'",
  "",
  unlist(lapply(titles_log, function(t) c(
    sprintf("**Supplementary Table %d.** %s", t$number, t$title),
    "", sprintf("*Legend:* %s", t$legend), ""))))
writeLines(titles_md, file.path(out_dir, "00-Titles-and-Legends.md"))

cat("\nAll supplementary tables written to", out_dir, "\n")
