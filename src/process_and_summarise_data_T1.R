#' @title Process and Summarise Data data for T1
#' @description This function processes raw data to filter, transform, and summarize it for table generation.
#' It also adds medication flags, computes baseline values, and calculates changes in various features.
#' Finally, it generates a summary table and exports it to HTML and PDF.
#' @param data_raw_path The file path to the raw data file (e.g., "data/data_raw.Rdata").
#' @param baseline_change_path The file path to the baseline change data file (e.g., "data/data_baseline_change.Rdata").
#' @param output_html The file path for the output HTML table (e.g., "out/tab1.html").
#' @param output_pdf The file path for the output PDF table (e.g., "out/tab1.pdf").
#' @param output_docx Optional file path for an editable Word table (e.g., "out/tab1.docx"); requires flextable and officer.
#' @return A gt table object.
#' @export
process_and_summarise_data_T1 <- function(data_raw_path, baseline_change_path, output_html, output_pdf, output_docx = NULL) {
  
  # Load raw data
  cat("Loading raw data...\n")
  load(data_raw_path)
  
  # Convert colData to data frame and filter rows
  cat("Filtering and transforming raw data...\n")
  df <- as.data.frame(colData(data)) |> 
    dplyr::filter(visitId == "M0" & interventionId != "S") |> 
    dplyr::mutate(
      complabel = ifelse(is.na(dropout_date), paste0(compliance, "<br>compliance"), "dropout<br>"),
      complabel = factor(complabel, levels = c("high<br>compliance", "medium<br>compliance", "low<br>compliance", "dropout<br>")),
      
      smoking_history = case_when(
        smoking_ever == "yes" ~ "Former smoker",
        smoking_ever == "no" ~ "Never smoker",
        smoking_ever == "unknown" ~ "unknown"
      ),
      smoking_history = factor(smoking_history, levels = c("Never smoker", "Former smoker", "unknown")),
      
      diet = case_when(
        diet == 'normal' ~ 'normal',
        diet != 'unknown' ~ 'vegetarian/vegan/pescetarian',
        diet == 'unknown' ~ 'unknown'
      ),
      diet = factor(diet, levels = c("normal", 'vegetarian/vegan/pescetarian', 'unknown')),
      
      activity = case_when(
        is.na(intactcurr) ~ "unknown",
        intactcurr %in% c("0") ~ "no intense activity",
        intactcurr %in% c("30 min", "1 h", "1.5 h", "2 h") ~ "30-149 min",
        TRUE ~ "≥150 min"
      ),
      activity = factor(activity, levels = c("no intense activity", "30-149 min", "≥150 min", "unknown"))
    ) |> 
    dplyr::select(subjectId, age_at_consent, bmi_at_consent, mpstatrs, complabel, diet, smoking_history, activity, medtype, med_cur)
  
  # Process medications
  cat("Processing medication data...\n")
  df_sep <- df |> 
    dplyr::select(subjectId, medtype, med_cur) |> 
    tidyr::separate_rows(medtype, sep = ";") |> 
    dplyr::mutate(medtype = case_when(
      medtype %in% c("antidepressant", "antihypertensive") ~ medtype,
      is.na(medtype) ~ NA_character_,
      TRUE ~ "other"
    ))
  
  medications_with_flags <- df_sep |> 
    dplyr::mutate(
      antidepressant = ifelse(med_cur == 'yes' & medtype == "antidepressant", 1, 0),
      antihypertensive = ifelse(med_cur == 'yes' & medtype == "antihypertensive", 1, 0),
      other = ifelse(med_cur == 'yes' & !(medtype %in% c("antidepressant", "antihypertensive")), 1, 0)
    )
  
  med_summary <- medications_with_flags |> 
    dplyr::group_by(subjectId) |> 
    dplyr::summarise(
      antidepressant = coalesce(max(antidepressant), 0),
      antihypertensive = coalesce(max(antihypertensive), 0),
      other = coalesce(max(other), 0)
    ) |> 
    dplyr::mutate(across(c("antidepressant", "antihypertensive", "other"), ~ ifelse(. == 1, "yes", "no"))) |> 
    dplyr::ungroup()
  
  df <- df |> 
    dplyr::left_join(med_summary)
  
  # Compute baseline values
  cat("Computing baseline values...\n")
  baseline <- as.data.frame(wideFormat(data[c("sysbp", "diabp", "cholesterol", "triglycerides", "hba1c", "glucose", "hemoglobin"), , c('Functional sports exam', 'Blood haemogram')], colDataCols = c("visitId", "subjectId"))) |> 
    dplyr::filter(visitId == "M0") 
  
  df <- df |> 
    dplyr::left_join(baseline, by = 'subjectId') |> 
    dplyr::select(-c(primary, visitId)) |> 
    dplyr::mutate(Functional.sports.exam_diabp = as.numeric(Functional.sports.exam_diabp)) 
  
  # Load baseline change data and compute changes
  cat("Loading baseline change data and computing changes...\n")
  load(baseline_change_path)
  
  change <- as.data.frame(wideFormat(data[c("sysbp", "diabp", "cholesterol", "triglycerides", "hba1c", "glucose", "hemoglobin", "bmi"), , c('Functional sports exam', 'Blood haemogram', 'Body composition')], colDataCols = c("visitId", "subjectId"))) |> 
    dplyr::filter(visitId == "M6") |> 
    dplyr::rename_with(~ paste0("delta_", .), -c("primary", "visitId", "subjectId"))
  
  df <- df |> 
    dplyr::left_join(change, by = 'subjectId') |> 
    dplyr::select(-c(primary, visitId, medtype)) |> 
    dplyr::mutate(delta_Functional.sports.exam_diabp = as.numeric(delta_Functional.sports.exam_diabp)) 
  
  # Process BMI changes for M2 and M4
  cat("Processing BMI changes for M2 and M4...\n")
  change <- as.data.frame(wideFormat(data["bmi", , 'Body composition'], colDataCols = c("visitId", "subjectId"))) |> 
    dplyr::filter(visitId %in% c("M2", "M4")) |> 
    tidyr::pivot_wider(id_cols = c("subjectId"), names_from = visitId, values_from = Body.composition_bmi) |> 
    dplyr::rename(M2_bmi = M2, M4_bmi = M4)
  
  df <- df |> 
    dplyr::left_join(change, by = 'subjectId') |> 
    dplyr::select(-c(subjectId))
  
  # Create binary grouping: dropout vs. all others combined (for p-values comparison)
  df <- df |>
    dplyr::mutate(
      dropout_vs_rest = factor(
        ifelse(complabel == "dropout<br>", "dropout", "other"),
        levels = c("other", "dropout")
      )
    )
  
  
  # Generate summary table
  cat("Generating summary table...\n")
  labels <- list(
    age_at_consent = '<b>Age at consent</b>',
    bmi_at_consent = gt::html('<b>BMI at consent</b> (kg/m²)'),
    M2_bmi = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M2'),
    M4_bmi = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M4'),
    delta_Body.composition_bmi = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    smoking_history = gt::html('<b>Smoking history</b>'),
    diet = gt::html('<b>Dietary preference</b>'),
    activity = gt::html('<b>Weekly intense activity (min)</b>'),
    mpstatrs = gt::html('<b>Postmenopausal</b>'),
    med_cur = gt::html('<b>Regular medication use</b>'),
    antihypertensive = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;Antihypertensive medication'),
    antidepressant = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;Antidepressant medication'),
    other = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;Other medication'),
    Functional.sports.exam_sysbp = gt::html('<b>Systolic blood pressure</b> (mmHg)'),
    delta_Functional.sports.exam_sysbp = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    Functional.sports.exam_diabp = "<b>Diastolic blood pressure</b> (mmHg)",
    delta_Functional.sports.exam_diabp = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    Functional.sports.exam_cholesterol = gt::html('<b>Total cholesterol</b> (mg/dL)'),
    delta_Functional.sports.exam_cholesterol = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    Functional.sports.exam_triglycerides = gt::html('<b>Triglycerides</b> (mg/dL)'),
    delta_Functional.sports.exam_triglycerides = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    Functional.sports.exam_hba1c = gt::html('<b>HbA1c</b> (%)'),
    delta_Functional.sports.exam_hba1c = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    Functional.sports.exam_glucose = gt::html('<b>Fasting glucose</b> (mg/dL)'),
    delta_Functional.sports.exam_glucose = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6'),
    Blood.haemogram_hemoglobin = gt::html('<b>Haemoglobin</b> (g/dL)'),
    delta_Blood.haemogram_hemoglobin = gt::html('&nbsp;&nbsp;&nbsp;&nbsp;∆ M6')
  )
  
  vars_to_summarise <- df |>
    dplyr::select(dplyr::any_of(names(labels))) |>
    names()
  
  
  # Main table (compliance columns)
  t1 <- df |> 
    dplyr::select(complabel, dplyr::any_of(names(labels))) |> 
    gtsummary::tbl_summary(
      by = 'complabel',
      type = list(Functional.sports.exam_diabp ~ "continuous", delta_Functional.sports.exam_diabp ~ "continuous"),
      label = labels,
      digits = list(
        gtsummary::all_continuous() ~ 1,
        # triglycerides (mg/dL) as integers so median (Q1, Q3) fits on one line
        c(Functional.sports.exam_triglycerides, delta_Functional.sports.exam_triglycerides) ~ 0
      ),
      missing = "no",
      statistic = list(
        gtsummary::all_continuous() ~ "{mean} ({sd})",
        Functional.sports.exam_triglycerides ~ "{median} ({p25}, {p75})",
        delta_Functional.sports.exam_triglycerides ~ "{median} ({p25}, {p75})"
      )
    ) |>
    gtsummary::add_overall()

  # --- Auxiliary table: dropout vs rest, only to extract the p-values ---
  # Only test variables observed in dropouts (∆ M6 is missing for all dropouts)
  vars_testable <- vars_to_summarise[
    vapply(vars_to_summarise, function(v) any(!is.na(df[[v]][df$dropout_vs_rest == "dropout"])), logical(1))
  ]

  t_pval <- df |>
    dplyr::select(dropout_vs_rest, dplyr::all_of(vars_testable)) |>
    gtsummary::tbl_summary(
      by = 'dropout_vs_rest',
      type = list(dplyr::any_of(c("Functional.sports.exam_diabp", "delta_Functional.sports.exam_diabp")) ~ "continuous"),
      label = labels[names(labels) %in% vars_testable],
      missing = "no"
    ) |>
    gtsummary::add_p()
  
  
  # P values with two decimals; values that would otherwise print as ">0.99"
  # (e.g. Fisher's exact p = 1 for sparse medication categories) are shown as
  # their actual value ("1.00") rather than a censored ">0.99"
  fmt_p <- function(x) {
    out <- gtsummary::style_pvalue(x, digits = 2)
    hi <- !is.na(x) & x > 0.99
    out[hi] <- sprintf("%.2f", x[hi])
    out
  }

  # --- Merge the p-value column into the main table ---
  # (one p value per variable, on its label row)
  t1 <- gtsummary::modify_table_body(
    t1,
    ~ dplyr::left_join(
      .x,
      t_pval$table_body |>
        dplyr::filter(row_type == "label") |>
        dplyr::select(variable, row_type, p.value),
      by = c("variable", "row_type")
    )
  ) |>
    gtsummary::modify_header(p.value ~ "<b>P value</b><br>dropout vs. rest") |>
    gtsummary::modify_fmt_fun(p.value ~ fmt_p) |>
    gtsummary::modify_header(gtsummary::all_stat_cols() ~ "<b>{level}</b><br>n = {n}") |>
    gtsummary::modify_header(stat_0 ~ "<b>{level}</b><br><br>n = {n}")

  # --- Table legend ---
  n_drop <- sum(df$dropout_vs_rest == "dropout")
  n_rest <- sum(df$dropout_vs_rest == "other")
  n_multi_med <- sum(rowSums(df[, c("antihypertensive", "antidepressant", "other")] == "yes") > 1)

  legend <- paste0(
    "P values compare participants who dropped out (n = ", n_drop, ") with all other participants ",
    "(n = ", n_rest, "; high, medium and low compliance groups combined). ",
    "Continuous variables were compared using the Wilcoxon rank-sum test; categorical variables using ",
    "Pearson's χ² test or, where any expected cell count was &lt;5, Fisher's exact test. ",
    "P values are not adjusted for multiple testing. ",
    "Medication categories are not mutually exclusive (", n_multi_med, " participant",
    ifelse(n_multi_med == 1, "", "s"), " reported medication from more than one category); ",
    "because few participants used individual medication classes, these comparisons have limited statistical power. ",
    "∆ M2, ∆ M4 and ∆ M6 denote change from baseline (M0). ",
    "M6 data are not available for participants who dropped out, so no P value is given for ∆ M6."
  )

  
  # Convert to gt and customize the table appearance
  cat("Customizing table appearance...\n")
  t2 <- t1 |> 
    gtsummary::as_gt() |> 
    gt::fmt_markdown(columns = c("label")) |>
    gt::text_transform(
      locations = gt::cells_body(),
      fn = function(x) {
        gsub("NA \\(NA(, NA)?\\)", "--", x)
      }
    ) |>
    gt::tab_options(
      table.width = gt::px(720),
      table.font.size = 12,
      column_labels.font.size = 13,
      table.font.names = "Helvetica",
      source_notes.font.size = 11
    ) |>
    gt::opt_stylize(style = 3) |>
    # vertical divider after the "Overall" column (previously gtExtras::gt_add_divider)
    gt::tab_style(
      style = gt::cell_borders(sides = "right", color = "grey", style = "solid", weight = gt::px(1)),
      locations = list(gt::cells_body(columns = "stat_0"), gt::cells_column_labels(columns = "stat_0"))
    ) |>
    gt::cols_align(align = 'right', columns = dplyr::contains("stat_")) |>
    # keep summary statistics (e.g. "90.0 (68.0, 120.5)") on one line
    gt::tab_style(
      style = gt::cell_text(whitespace = "nowrap"),
      locations = gt::cells_body(columns = dplyr::contains("stat_"))
    ) |>
    gt::tab_source_note(source_note = gt::html(legend))
  
  # Save the table to HTML and PDF
  cat("Saving the table to HTML and PDF...\n")
  gt::gtsave(t2, file = output_html)
  pagedown::chrome_print(output_html, output = output_pdf)

  if (!is.null(output_docx)) {
    cat("Saving editable Word table...\n")
    export_T1_docx(t1, legend, output_docx)
  }

  cat("Process completed successfully!\n")

  return(list(table = t2,
              data = df))
}


#' @title Export Table 1 as an editable Word table
#' @description Converts the gtsummary Table 1 into a native Word table (flextable), translating the
#' HTML used for the gt/HTML version (bold variable names, indentation, line breaks in headers)
#' into Word formatting, and adds the legend as a table footer. Page: A4 portrait.
#' @param t1 The gtsummary table built in process_and_summarise_data_T1 (incl. merged p values).
#' @param legend Legend text (may contain HTML entities).
#' @param path Output .docx path.
export_T1_docx <- function(t1, legend, path) {

  strip_html <- function(x) {
    x <- gsub("<br\\s*/?>", "\n", x)
    x <- gsub("<[^>]+>", "", x)
    x <- gsub("&nbsp;", "", x, fixed = TRUE)
    x <- gsub("&lt;", "<", x, fixed = TRUE)
    x <- gsub("&gt;", ">", x, fixed = TRUE)
    x <- gsub("&amp;", "&", x, fixed = TRUE)
    x <- gsub("**", "", x, fixed = TRUE)
    x <- gsub("\n+", "\n", x)
    trimws(x)
  }

  # Formatted cell contents (p value formatting and "label, statistic" merge already applied)
  tb <- as.data.frame(gtsummary::as_tibble(t1, col_labels = FALSE))
  row_type <- t1$table_body$row_type
  stopifnot(nrow(tb) == length(row_type))

  # Row formatting: indent factor levels and the ∆ sub-rows; bold variable names
  raw_label <- tb$label
  indent <- row_type == "level" | grepl("^(&nbsp;)+", raw_label)
  has_bold <- grepl("^<b>.*?</b>", raw_label, perl = TRUE)
  bold_part <- sub("^<b>(.*?)</b>.*$", "\\1", raw_label, perl = TRUE)
  rest_part <- gsub("<[^>]+>", "", sub("^<b>.*?</b>", "", raw_label, perl = TRUE))

  tb$label <- strip_html(raw_label)
  stat_cols <- grep("^stat_", names(tb), value = TRUE)
  tb[stat_cols] <- lapply(tb[stat_cols], function(x) gsub("NA \\(NA(, NA)?\\)", "--", x))
  tb[] <- lapply(tb, function(x) ifelse(is.na(x), "", x))

  # Column headers (HTML line breaks -> Word line breaks)
  hdr <- t1$table_styling$header
  hdr <- hdr[match(names(tb), hdr$column), ]
  header_labels <- stats::setNames(as.list(strip_html(hdr$label)), hdr$column)

  rule <- officer::fp_border(color = "black", width = 1)
  divider <- officer::fp_border(color = "grey60", width = 0.5)

  ft <- flextable::flextable(tb) |>
    flextable::set_header_labels(values = header_labels)

  for (i in which(has_bold)) {
    ft <- flextable::mk_par(
      ft, i = i, j = "label",
      value = flextable::as_paragraph(flextable::as_b(bold_part[i]), rest_part[i])
    )
  }

  ft <- ft |>
    flextable::add_footer_lines(strip_html(legend)) |>
    flextable::font(fontname = "Arial", part = "all") |>
    flextable::fontsize(size = 8, part = "all") |>
    flextable::bold(part = "header") |>
    flextable::align(j = "label", align = "left", part = "all") |>
    flextable::align(j = c(stat_cols, "p.value"), align = "right", part = "header") |>
    flextable::align(j = c(stat_cols, "p.value"), align = "right", part = "body") |>
    flextable::align(align = "left", part = "footer") |>
    flextable::valign(valign = "bottom", part = "header") |>
    flextable::padding(padding.top = 1, padding.bottom = 1, part = "body") |>
    flextable::padding(j = c(stat_cols, "p.value"), padding.left = 2, padding.right = 3, part = "all") |>
    flextable::padding(i = which(indent), j = "label", padding.left = 14, part = "body") |>
    # rows size to content (default 0.25in minimum height is treated as "at least" by some viewers)
    flextable::height_all(height = 0.1, part = "body") |>
    flextable::hrule(rule = "auto", part = "all") |>
    flextable::border_remove() |>
    flextable::hline_top(border = rule, part = "header") |>
    flextable::hline_bottom(border = rule, part = "header") |>
    flextable::hline_bottom(border = rule, part = "body") |>
    flextable::vline(j = "stat_0", border = divider, part = "header") |>
    flextable::vline(j = "stat_0", border = divider, part = "body") |>
    flextable::width(j = "label", width = 1.95) |>
    flextable::width(j = stat_cols, width = 0.83) |>
    flextable::width(j = "p.value", width = 0.6) |>
    flextable::set_table_properties(layout = "fixed")

  section <- officer::prop_section(
    page_size = officer::page_size(orient = "portrait", width = 8.27, height = 11.69),  # A4
    page_margins = officer::page_mar(top = 0.79, bottom = 0.79, left = 0.79, right = 0.79,
                                     header = 0.3, footer = 0.3, gutter = 0)
  )
  flextable::save_as_docx(ft, path = path, pr_section = section)

  invisible(ft)
}
