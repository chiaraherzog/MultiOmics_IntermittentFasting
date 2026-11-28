#' @name multi_network_diagram
#' @param features Features that should be included in the diagram
#' @param seed set for the layout
#' @param layout layout option
#' @param legend should a lgend be printed?

rmcorr_diag <- function(feature, corrObj){
  
  # extrace corrs with that feature
  tmp <- corrObj |> 
    dplyr::filter(grepl(feature, measure1) | grepl(feature, measure2)) |>
    dplyr::mutate(measure_cor = ifelse(grepl(feature, measure1), label2, label1),
                  assay_cor = ifelse(grepl(feature, measure1), assay2, assay1)) 
  
  # Relabel assays for this specific plot
  assaylabels <- c("Flow cytometry: white blood cell staining" = "Flow cytometry:\nimmune cells",
                   "Flow cytometry: T cell staining" = "Flow cytometry:\nimmune cells",
                   "Flow cytometry: stimulated T cells" = "Flow cytometry:\nimmune cell stimulation",
                   "Flow cytometry: unstimulated T cells" = "Flow cytometry:\nimmune cell stimulation",
                   "Blood haemogram" = "Routine\nbloods",
                   "Skin histology and transepidermal water loss assay" = "Functional\nclinical features",
                   "Body composition" = "Body\ncomposition",
                   "Vascular and body sonography" = "Functional\nclinical features",
                   'Functional sports exam' = "Functional\nclinical features",
                   "Composite methylation scores: buccal" = "Buccal methylation\nbiomarkers",
                   "Composite methylation scores: cervical" = "Cervical methylation\nbiomarkers",
                   "Composite methylation scores: blood" = "Blood methylation\nbiomarkers",
                   "Urine nuclear magnetic resonance: normalized" = "Urine\nmetabolome",
                   "Saliva nuclear magnetic resonance: normalized" = "Saliva\nmetabolome",
                   "Saliva nuclear magnetic resonance: normalized-log" = "Saliva\nmetabolome-log",
                   "Urine nuclear magnetic resonance: normalized-log" = "Urine\nmetabolome-log",
                   "Saliva microbiome: families" = "Oral\nmicrobiome",
                   "Stool microbiome: families" = "Gut\nmicrobiome",
                   "Immune age: general" = "Immune\nage",
                   "ImmuneSMK" = 'ImmuneSMK')
  
  col12 <- grDevices::colorRampPalette(cols[c(8, 1,2,3,5,4,6,7)])(13)
  grid.col = c("Flow cytometry:\nimmune cells" = col12[11],
               "Immune\nage" = col12[10],
               "Routine\nbloods" = col12[9],
               "Body\ncomposition" = col12[8],
               "Functional\nclinical features" = col12[7],
               "Cervical methylation\nbiomarkers" = col12[6],
               "Buccal methylation\nbiomarkers" = col12[5],
               "Blood methylation\nbiomarkers" = col12[4],
               "Oral\nmicrobiome" = col12[3],
               "Gut\nmicrobiome" = col12[2],
               "Urine\nmetabolome" = col12[1],
               "Saliva\nmetabolome" = col12[12],
               "Flow cytometry:\nimmune cell stimulation" = col12[13])
  
  tmp <- tmp |> 
    dplyr::mutate(assay_cor = recode(assay_cor, !!! assaylabels))
  
  # fix immune labels 
  tmp <- tmp |> 
    dplyr::mutate(measure_cor = gsub("ImmAge_gen", "ImmuneAge", measure_cor),
                  measure_cor = gsub("[-]", "<sup>-</sup>", measure_cor),
                  measure_cor = gsub("[+]", "<sup>+</sup>", measure_cor),
                  measure_cor = gsub("terminally differentiated", "term. diff.", measure_cor),
                  measure_cor = gsub("VO2peak", "VO<sub>2</sub>peak", measure_cor)
    )
  
  p <- tmp |> 
    ggplot(aes(x = r,
               y = forcats::fct_reorder(measure_cor, r),
               size = -log10(p),
               colour = assay_cor)) +
    geom_point(alpha = 0.9) +
    geom_vline(xintercept = 0, linetype = 'dotted') +
    coord_cartesian(xlim = c(-1, 1)) +
    theme_bw() +
    theme(axis.title.x = element_markdown(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_markdown()) +
    scale_colour_manual(values = grid.col,
                        name = '') +
    scale_size_continuous(range = c(2, 6),
                          limits = c(2, 40),
                          name = '-log10(p value)') +
    labs(x = 'r<sub>rm</sub>',
         y = '',
         subtitle = feature)
  
  return(p)
  
}
