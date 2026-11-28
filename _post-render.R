# Run by Quarto after `quarto render` (project: post-render in _quarto.yml).
# Quarto leaves empty <page>_files/mediabag/ folders next to the qmds when the project sits
# in Dropbox. Remove them. `rmdir` only deletes empty folders, so nothing with content is touched.

for (d in list.files(".", pattern = "_files$", include.dirs = TRUE)) {
  if (!dir.exists(d)) next
  for (sub in c(file.path(d, "mediabag"), d)) {
    if (dir.exists(sub)) suppressWarnings(system2("rmdir", shQuote(sub), stdout = FALSE, stderr = FALSE))
  }
}
