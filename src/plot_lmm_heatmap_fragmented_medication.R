#' @param exp which experiment should be plotted
#' @param lmm_data_overall General model with antihypertensive medication term (no interaction) (out_lmm_med$`Medication general (all)`)
#' @param lmm_data_int Data from model with additional interaction term. (out_lmm_med$`Medication interaction (all)`)
#' @param cols Colour palette (leave blank for default colours [recommended], but can be altered if desired)
#' @param FDR should p-values be corrected? default to F
#' @return ComplexHeatmap object
#' 
# version made for post hoc sensitivity checks on baseline antihypertensive medication use (cloned from plot_lmm_heatmap_fragmented_menopause.R)
# models run on all participants (I and K)
# option to FDR correct p-values, for each term (and category) separately 
# all terms with p.corrected < 0.05 are plotted.
# for uncorrected p-values, all rows with p < 0.05 are plotted

# main function
plot_lmm_heatmap_frag_med <- function(exp,
                                  lmm_data_overall,
                                  lmm_data_int,
                                  cols = c("#1b69a1",
                                           "#48a0af",
                                           "#f39668",
                                           "#ec6669"),
                                  fdr = T){
  
  if(!require("gtools")){
    install.packages("gtools")
  }
  
  library(stringr)
  library(purrr)
  library(openxlsx)
  library(rcartocolor)
    
  tmp1 <- lmm_data_overall |> 
    dplyr::filter(purrr::map_lgl(x, ~ any(stringr::str_detect(.x, exp)))) |> 
    dplyr::select(x|contains(c("antihypertensiveyes"))) |> 
    dplyr::select(!contains(c("std.")))
    
  tmp3 <- lmm_data_int |> 
    dplyr::filter(purrr::map_lgl(x, ~ any(stringr::str_detect(.x, exp)))) %>%
    dplyr::select(!contains(c("std.", "age_at_consent", "bmi_at_consent","interventionIdK",
                              "estimate_antihypertensiveyes",
                              "p.value_antihypertensiveyes"))) %>% 
    dplyr::select(!ends_with(c("visitIdM2", "visitIdM4", "visitIdM6", "visitIdM2_adj",
                               "visitIdM4_adj", "visitIdM6_adj",
                               "group")))
    
  tmp <- tmp1 |> 
    dplyr::full_join(tmp3, by = "x") |> 
    dplyr::filter(!grepl("families_clr|ASVs_ASV|Saliva nuclear", x))
    
  
  p_value_columns <- grep("^p\\.value", names(tmp), value = TRUE)
  
  custom_stars_pval <- function(pvals) {
    sapply(pvals, function(pval) {
      if (is.na(pval)) {
        return("")  # Return an empty string for NA values
      } else {
        # Convert p-values to significance stars
        result <- cut(pval, breaks = c(0, 0.001, 0.01, 0.05, 1), 
                      labels = c("***", "**", "*", ""), right = FALSE)
        # Ensure the result is returned as a character
        return(as.character(result))
      }
    })
  }
  
  if(fdr){
    tmpfdr <- FDRcorr(tmp, append = F)
    
    for (col in p_value_columns) {
      tmp[[col]] <- ifelse(is.na(tmpfdr[[col]]), "",
                           ifelse(tmpfdr[[col]] < 0.05,
                                  paste0("<b>", custom_stars_pval(tmp[[col]]), "</b>"), 
                                  custom_stars_pval(tmp[[col]])))
    }
    
  } else {
    
    for (col in p_value_columns) {
      tmp[[col]] <- ifelse(is.na(tmp[[col]]), "",
                           ifelse(tmp[[col]] < 0.05,
                                  paste0("<b>", custom_stars_pval(tmp[[col]]), "</b>"), 
                                  custom_stars_pval(tmp[[col]])))
    }
    
  }
  

  # Filter only those where at least one is significant
  tmp <- tmp |> 
    filter_at(vars(starts_with("p.value")), any_vars(grepl("**", ., fixed = TRUE)))
    
  ## Split feature names into label/ome, fix names, order by ome ##----
  tmp <- tmp |> 
    dplyr::mutate(x = gsub("_clr", "", x)) |>
    tidyr::separate(x, "_", into = c("assay", "x"), extra = 'merge')
  
  load("src/vars.Rdata")
  
  tmp <- tmp |>
    dplyr::left_join(dplyr::select(vars, x, label, assay, assay2)) |> 
    dplyr::mutate(x = label,
                  
                  assay2 = case_when(assay2 %in% c('Blood test') | assay == 'Blood haemogram' ~ "Routine bloods",
                                                   assay2 %in% c("Functional exercise capacity",
                                                                 "Body weight and composition") | assay %in% c("Body composition", "Functional sports exam") ~ "Functional clinical features",
                                                   grepl("Flow cytometry", assay) ~ "Immune cells",
                                                   grepl("cervical", assay) ~ "Cervical methylation biomarkers",
                                                   grepl("buccal", assay) ~ "Buccal methylation biomarkers",
                                                   grepl("blood", assay) & grepl("methylation", assay) ~ "Blood methylation biomarkers",
                                                   grepl("ASV", assay) & grepl("Saliva", assay) ~ "Oral microbiome: ASVs",
                                                   grepl("families", assay) & grepl("Saliva", assay) ~ "Oral microbiome: families",
                                                   grepl("ASV", assay) & grepl("Stool", assay) ~ "Gut microbiome: ASVs",
                                                   grepl("families", assay) & grepl("Stool", assay) ~ "Gut microbiome: families",
                                                   grepl("magnetic", assay) & grepl("Urine", assay) ~ "Urine metabolome",
                                     grepl("magnetic", assay) & grepl("Saliva", assay) ~ "Saliva metabolome",
                                                   TRUE ~ NA),
  
                  assay = assay2) |> 
    dplyr::select(-c(assay2, label)) |> 
    dplyr::relocate(assay, x)
  
  # order by ome
  tmp <- tmp |> dplyr::mutate(assay = factor(assay, levels = c("Routine bloods",
                                                               "Functional clinical features",
                                                               "Blood methylation biomarkers",
                                                               "Buccal methylation biomarkers",
                                                               "Cervical methylation biomarkers",
                                                               "Immune cells",
                                                               "Oral microbiome: families",
                                                               "Gut microbiome: families",
                                                               "Urine metabolome"))) |> 
    droplevels() |> 
    arrange(assay)
  
  xcol = list(assay = c("Routine bloods" = "#0d3b66",
                        "Functional clinical features" = "#1b69a1",
                        "Blood methylation biomarkers" = "#48a0af",
                        "Buccal methylation biomarkers" = "#71b5a9",
                        "Cervical methylation biomarkers" = "#f39668",
                        "Immune cells" = "#ec6669",
                        "Oral microbiome: families" = "#bd647d",
                        "Gut microbiome: families" = "#832c9b",
                        "Urine metabolome" =  "#5f70a8"))
  
  ## Column splits and labels ##---- 
  col_split <- c("medication", "medication:time","medication:time","medication:time")
  col_split <- factor(col_split, levels = c("medication", "medication:time"))
  col_labs <- c("","M2", "M4", "M6")
  
  row_labs <- ifelse(tmp$`p.value_visitIdM6:antihypertensiveyes` == "*" |
                     tmp$`p.value_visitIdM6:antihypertensiveyes` == "**" |
                     tmp$`p.value_visitIdM6:antihypertensiveyes` == "***" |
                     tmp$`p.value_visitIdM6:antihypertensiveyes` == ".",
                     paste0("**", tmp$x, "**"),
                     tmp$x)
  
  row_labs <- ifelse(grepl("<b>", tmp$`p.value_visitIdM6:antihypertensiveyes`, fixed = TRUE) | 
                       grepl("<b>", tmp$`p.value_visitIdM4:antihypertensiveyes`, fixed = TRUE) |
                       grepl("<b>", tmp$`p.value_visitIdM2:antihypertensiveyes`, fixed = TRUE) |
                       grepl("<b>", tmp$p.value_antihypertensiveyes, fixed = TRUE),
                     paste0("**", tmp$x, "**"),  # FDR significant (bold)
                            tmp$x)
  
  # ome annotation
  ha <- rowAnnotation(assay = tmp$assay,
                      col = xcol)

  ## Draw heatmap ##---- 
  
  # Indices
  ind_est <- grep("estimate", colnames(tmp))  
  ind_p <- grep("p.value", colnames(tmp))
  
  cell_fun <- function(j, i, x, y, width, height, fill) {
    full_text <- as.matrix(tmp[, ind_p])[i, j]
    if (grepl("<b>", full_text)) {
      clean_text <- gsub("<b>|</b>", "", full_text)
      grid.text(clean_text, x = x, y = y, 
                gp = gpar(fontsize = 7, fontface = "bold", fontfamily = "Arial Black"), just = "centre")
    } else {
      grid.text(full_text, x = x, y = y, 
                gp = gpar(fontsize = 7, fontface = "plain", col = 'grey20'), just = "centre")
    }
  }

  p <- Heatmap(as.matrix(tmp[,ind_est]),
               name = 'estimate\n(scaled)',
                
               # Row details
               row_labels = gt_render(row_labs),
               row_names_side = 'left',
                cluster_rows = F,
                cluster_row_slices = F,
               show_row_dend = F, 
               row_title = NULL,
               
                # Row annotation
               left_annotation = ha,
               
                # Column details
                column_labels = col_labs,
                column_title = c("Model 8a\n(medication)", "Model 8b\n(interaction)"),
                column_title_gp = grid::gpar(fontsize = 9),
                column_gap = unit(3, "mm"),
                column_split = col_split,
                cluster_columns = F,
                show_column_dend = F,
                
                # Annotation
                cell_fun = cell_fun,
                
                # Colours
               na_col = 'white',
               col = circlize::colorRamp2(breaks = seq(-max(abs(na.omit(tmp[,ind_est]))),
                                                       max(abs(na.omit(tmp[,ind_est]))),
                                                       length.out = 30),
                                          colors = colorRampPalette(c(cols[c(1, 2)],
                                                                       "grey95", cols[c(3, 4)]))(30)
                                           #                            # colors = rev(color("batlow")(5)),
                                           #                            # colors = rev(cols[c(2,5,4, 6, 7)])
                ),
                
               # Titles
               row_names_gp = grid::gpar(fontsize = 9),
                column_names_gp = grid::gpar(fontsize = 9),
                
                # Borders
                border_gp = gpar(lwd = 0.5),
                border = T)  
  
  
  return(p)
  
}
