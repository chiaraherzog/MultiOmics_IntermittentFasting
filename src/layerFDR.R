#' Within-layer FDR for LMM output tables
#'
#' Computes Benjamini-Hochberg adjusted p values within data layer (the groups
#' defined in FDRcorr()) on a full LMM result table, i.e. BEFORE any subsetting,
#' relabelling or permutation filtering. Heatmap functions use this so that
#' "bold = FDR < 0.05" means the same thing as the FDR columns in the
#' Supplementary Tables.
#'
#' @param df LMM output (e.g. out_lmm$`Minimal model`) with key column `x`
#'   ("<assay>_<feature>") and p.value_* columns. Should contain the whole data
#'   layer (all features of the assay), not a plotted subset.
#' @return data frame with the original `x` key and the p.value_* columns
#'   replaced by their FDR-adjusted values, in the same row order as `df`.
layerFDR <- function(df) {
  source(here::here("src/FDRcorr.R"))

  pcols <- grep("^p\\.value", colnames(df), value = TRUE)
  adj <- FDRcorr(as.data.frame(df)[, c("x", pcols)], append = TRUE)

  stopifnot(nrow(adj) == nrow(df))
  if (any(is.na(adj$group))) {
    warning("layerFDR: assays without an FDR group (pooled together): ",
            paste(unique(adj$assay[is.na(adj$group)]), collapse = ", "))
  }

  out <- as.data.frame(adj)[, paste0(pcols, "_adj"), drop = FALSE]
  colnames(out) <- pcols
  out$x <- df$x
  out[, c("x", pcols)]
}
