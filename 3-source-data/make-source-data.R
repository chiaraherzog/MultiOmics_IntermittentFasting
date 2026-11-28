# make-source-data.R (IF paper) ----------------------------------------------
# Builds the Source Data file for Nature Communications from the per-panel files in srcdata/.
#
#   srcdata/<label>.txt   one tab-separated file per data panel, written by the `sourcedata.*`
#                         chunks of the figure pages (label = final panel label, e.g. 2a, s14d;
#                         panels with several tables use <label>.<part>.txt, e.g. 3c.blood.txt)
#
# Output: SourceData-nov2026/Source_Data.xlsx
#   * README sheet: one row per panel (figure, panel, sheet, rows, columns)
#   * one sheet per figure ("Figure 2", "Supplementary Figure 14"), panels stacked
#     top to bottom, each under a bold "Figure 2a" title row
#
# Before writing, every file is screened for anything that could identify a participant.
# The script stops (and writes nothing) if a file has
#   * an identifier-like column (subjectId, sample id, barcode, dates, birth, ...),
#   * values that look like study ids (I024, K051, S012), array barcodes or calendar dates,
#   * an age column with decimals (ages are rounded to whole years),
#   * a non-integer `id` column (ids must come from src/anonymise_ids.R).
#
# Rerun:  Rscript 3-source-data/make-source-data.R   (from the repository root)

suppressPackageStartupMessages({
  library(dplyr)
  library(here)
  library(openxlsx)
})
here::i_am("3-source-data/make-source-data.R")

src_dir <- Sys.getenv("SRCDATA_DIR", here("srcdata"))
out_dir <- Sys.getenv("SOURCEDATA_OUT", here("SourceData-nov2026"))
dir.create(out_dir, showWarnings = FALSE)

# -- read and label panels ---------------------------------------------------------
files <- list.files(src_dir, pattern = "\\.txt$", full.names = TRUE)
stopifnot(length(files) > 0)

panels <- tibble(file = files, label = sub("\\.txt$", "", basename(files))) |>
  mutate(
    supp   = grepl("^s", label),
    fig_no = as.integer(sub("^s?([0-9]+).*$", "\\1", label)),
    rest   = sub("^s?[0-9]+", "", label),                       # e.g. "a", "n-q", "c.blood", "cd"
    letters_part = sub("\\..*$", "", rest),
    part   = ifelse(grepl("\\.", rest), sub("^[^.]*\\.", "", rest), NA_character_),
    figure = ifelse(supp, paste("Supplementary Figure", fig_no), paste("Figure", fig_no)),
    letters_disp = case_when(
      grepl("-", letters_part) ~ sub("-", "–", letters_part),
      nchar(letters_part) == 2 ~ paste0(substr(letters_part, 1, 1), "–", substr(letters_part, 2, 2)),
      TRUE ~ letters_part
    ),
    title = paste0(figure, letters_disp, ifelse(is.na(part), "", paste0(" (", part, ")")))
  ) |>
  arrange(supp, fig_no, letters_part, part)

read_panel <- function(f) {
  utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("NA", ""), quote = "", comment.char = "")
}
data_list <- setNames(lapply(panels$file, read_panel), panels$label)

# -- privacy screen ----------------------------------------------------------------
bad_col_pattern <- paste0("(?i)^(subject|subjectid|subject_id|sampleid|sample_id|sample_name|",
                          "samplename|primary|patient|patientid|participant|participantid|",
                          "basename|barcode|sentrix.*|array.*id|slide|dob|birth.*|",
                          ".*date.*|timestamp|email|initials)$")
bad_value_patterns <- c(
  study_id      = "(^|[^A-Za-z0-9])[IKS][0-9]{3}([^0-9]|$)",
  array_barcode = "[0-9]{9,}_R[0-9]{2}C[0-9]{2}",
  iso_date      = "(^|[^0-9])(19|20)[0-9]{2}-[01][0-9]-[0-3][0-9]",
  dotted_date   = "(^|[^0-9])[0-3]?[0-9]\\.[01]?[0-9]\\.(19|20)[0-9]{2}"
)

problems <- list()
flag <- function(label, msg) problems[[length(problems) + 1]] <<- paste0(label, ": ", msg)

for (lab in names(data_list)) {
  d <- data_list[[lab]]
  cols <- names(d)
  hit <- cols[grepl(bad_col_pattern, cols, perl = TRUE)]
  if (length(hit)) flag(lab, paste("identifier-like column(s):", paste(hit, collapse = ", ")))
  if (any(cols == "")) flag(lab, "unnamed column (row names written to file?)")

  chr <- cols[vapply(d, is.character, logical(1))]
  for (cc in chr) {
    v <- unique(d[[cc]][!is.na(d[[cc]])])
    for (p in names(bad_value_patterns)) {
      m <- v[grepl(bad_value_patterns[[p]], v, perl = TRUE)]
      if (length(m)) flag(lab, sprintf("%s-like values in column '%s' (e.g. %s)", p, cc,
                                       paste(utils::head(m, 3), collapse = "; ")))
    }
  }
  age_cols <- cols[grepl("(?i)^(chronological_)?age(_at_baseline|_baseline|_years)?$", cols, perl = TRUE)]
  for (cc in age_cols) {
    x <- suppressWarnings(as.numeric(d[[cc]]))
    if (any(!is.na(x) & abs(x - round(x)) > 1e-9)) flag(lab, sprintf("column '%s' has non-integer ages", cc))
  }
  if ("id" %in% cols) {
    x <- suppressWarnings(as.numeric(d$id))
    if (any(is.na(x) & !is.na(d$id)) || any(abs(x - round(x)) > 1e-9, na.rm = TRUE))
      flag(lab, "column 'id' is not an integer (use anon_ids())")
  }
  # a header with one field fewer than the data makes read.delim use the first column as row names
  if (!identical(rownames(d), as.character(seq_len(nrow(d)))))
    flag(lab, sprintf("row names written without a column name (e.g. %s)",
                      paste(utils::head(rownames(d), 3), collapse = "; ")))
}

if (length(problems)) {
  cat("Source data NOT written. Privacy screen found:\n", paste0("  - ", unlist(problems), "\n"), sep = "")
  quit(status = 1)
}

# -- write workbook ----------------------------------------------------------------
wb <- createWorkbook()
title_style  <- createStyle(textDecoration = "bold", fontSize = 12)
header_style <- createStyle(textDecoration = "bold", border = "bottom")

readme <- panels |>
  mutate(rows = vapply(data_list[label], nrow, integer(1)),
         columns = vapply(data_list[label], function(d) paste(names(d), collapse = ", "), character(1))) |>
  transmute(Figure = figure, Panel = title, Sheet = figure, Rows = rows, Columns = columns)

addWorksheet(wb, "README")
writeData(wb, "README", data.frame(x = c(
  "Source Data: Herzog et al., intermittent fasting multi-omics study.",
  "One sheet per figure; panels are stacked within each sheet under a bold title row.",
  "Participant identifiers are replaced by integers that are randomised separately for every panel,",
  "so rows can be linked within a panel (e.g. paired measurements) but not across panels.",
  "Visits: M0 (baseline), M2, M4, M6 (months). Arms: I, intermittent fasting; K, intermittent fasting with MCT supplement.",
  "")), colNames = FALSE)
writeData(wb, "README", readme, startRow = 8, headerStyle = header_style)
setColWidths(wb, "README", cols = 1:5, widths = c(26, 34, 26, 8, 80))

# Excel has no infinity: write columns holding Inf/-Inf (e.g. -log10(P) with P = 0) as text
inf_to_text <- function(d) {
  for (cc in names(d)) {
    if (is.numeric(d[[cc]]) && any(is.infinite(d[[cc]]))) d[[cc]] <- as.character(d[[cc]])
  }
  d
}

# Heatmap row labels carry the figure's markdown (**bold** = label printed in bold).
# In the workbook the markup is removed and kept as a TRUE/FALSE column next to the label.
markdown_to_flag <- function(d) {
  for (cc in names(d)) {
    v <- d[[cc]]
    if (!is.character(v)) next
    bold <- !is.na(v) & grepl("^\\*\\*.+\\*\\*$", v)
    if (!any(bold)) next
    d[[cc]] <- sub("^\\*\\*(.+)\\*\\*$", "\\1", v)
    pos <- match(cc, names(d))
    d <- cbind(d[seq_len(pos)], setNames(data.frame(bold), paste0(cc, "_bold_in_figure")),
               d[-seq_len(pos)])
  }
  d
}

for (fig in unique(panels$figure)) {
  addWorksheet(wb, fig)
  row <- 1
  for (i in which(panels$figure == fig)) {
    d <- markdown_to_flag(inf_to_text(data_list[[panels$label[i]]]))
    writeData(wb, fig, panels$title[i], startRow = row)
    addStyle(wb, fig, title_style, rows = row, cols = 1)
    writeData(wb, fig, d, startRow = row + 1, headerStyle = header_style)
    row <- row + nrow(d) + 3
  }
}

out_file <- file.path(out_dir, "Source_Data.xlsx")
saveWorkbook(wb, out_file, overwrite = TRUE)
cat(sprintf("Wrote %s: %d panels in %d figure sheets (%s rows in total)\n",
            out_file, nrow(panels), length(unique(panels$figure)),
            format(sum(readme$Rows), big.mark = ",")))
