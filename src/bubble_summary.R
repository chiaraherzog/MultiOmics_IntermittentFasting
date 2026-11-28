#' @name bubble_summary
#' @description
#' Creates df for bubble plot
#' @param lmmdat LMM data frame (minimal model)
#' @param t_test T test (overall)
#' @param vars list of variables to be included
#' @return Returns a data frame for the bubble diagram

bubble_summary <- function(lmmdat, t_test, vars){
  
  # Linear mixed models: main data, excluding metabolome
  dat <- lmmdat |> 
    tidyr::separate(x, into = c("assay", "Feature"), sep = "_", extra = "merge") |> 
    dplyr::inner_join(vars, by = c('assay' = 'assay',
                                   'Feature' = 'x'))|> 
    # Atlas subassay labels: haemogram/blood test kept separate; scfat/vifat fall
    # under assay2 "Body weight and composition" as in the atlas dictionary
    dplyr::mutate(assay = case_when((grepl('methylation', assay) & grepl('cervical', assay)) ~ 'Cervical methylation biomarkers',
                                    (grepl('methylation', assay) & grepl('buccal', assay)) ~ 'Buccal methylation biomarkers',
                                    (grepl('methylation', assay) & grepl('blood', assay)) ~ 'Blood methylation biomarkers',
                                    grepl("Skin", assay) ~ "Skin histology and TEWL",
                                    !is.na(assay2) ~ assay2,
                                    TRUE ~ assay)) |> 
    dplyr::select(assay, Feature, contains("p.value_visitId")) |>
    # Display labels (atlas subassay terminology); data keys stay Stool/Saliva
    dplyr::mutate(assay = dplyr::case_when(assay == "Saliva microbiome: families" ~ "Oral microbiome: families",
                                           assay == "Stool microbiome: families" ~ "Gut microbiome: families",
                                           assay == "Immune age: general" ~ "Immune age",
                                           TRUE ~ assay)) |>
    dplyr::filter(!grepl("ASVs|metabolome", assay))
  
  dat_m <- t_test |> 
    # tidyr::separate(rowname, into = c("assay", "Feature"), sep = "_", extra = "merge") |> 
    dplyr::inner_join(vars, by = c('assay' = 'assay',
                                   'x' = 'x'))|> 
    dplyr::filter(grepl("nuclear", assay)) |> 
    dplyr::mutate(assay = assay2) |> 
    dplyr::select(assay, x, starts_with("p_")) |> 
    dplyr::rename_with(~ gsub("p_", "p.value_visitId", .x), starts_with("p_"))
  
  dat <- dat |> 
    dplyr::bind_rows(dat_m) |> 
    pivot_longer(starts_with("p.value_visitIdM"), names_to = "visitId", values_to = "p.value") |> 
    mutate(significant = ifelse(p.value < 0.05, 1, 0)) |> 
    group_by(assay, visitId) |> 
    # features not measured at a visit (e.g. M0/M6-only) have NA p values: leave them
    # out of both numerator and denominator
    summarise(
      num_significant = sum(significant, na.rm = TRUE),
      n_tested = sum(!is.na(p.value)),
      proportion_significant = ifelse(n_tested > 0, num_significant / n_tested, NA_real_)) |> 
    ungroup()
  dat$visitId <- gsub("p.value_visitId","",dat$visitId)
  
  return(dat)
}