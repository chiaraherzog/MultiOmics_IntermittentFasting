## Helper function for plotting alpha-diversity over time
# Author: Charlotte Vavourakis

plotAlpha <- function(dat, rarmin, category){
  
  require(tidyverse)
  require(ampvis2)
  require(ggpubr)
  require(patchwork)
  require(rstatix)
  
  alphadiversity = amp_alphadiv(dat, measure = c("shannon", "simpson","observed","invsimpson"), rarefy = rarmin, richness = TRUE)
  
  # make long format
  out = alphadiversity %>%
    dplyr::select(subjectId,visitId, Shannon, Chao1) %>%
    pivot_longer(
      cols = c("Shannon","Chao1"),
      names_to = "index",
      values_to = "score",
      values_drop_na = TRUE
    )
  
  compare = list( c("M0", "M2"), c("M0", "M4"), c("M0", "M6") )
  
  # Paired two-sided Wilcoxon tests (visit vs M0), paired explicitly by participant.
  # (stat_compare_means(paired = TRUE) pairs values by row order, and rows are not
  # sorted by participant, so it compared unrelated samples.)
  paired_tests <- function(df) {
    ymax <- max(df$score, na.rm = TRUE)
    dplyr::bind_rows(lapply(seq_along(compare), function(i) {
      v <- compare[[i]][2]
      w <- df %>%
        dplyr::filter(visitId %in% c("M0", v)) %>%
        dplyr::select(subjectId, visitId, score) %>%
        tidyr::pivot_wider(names_from = visitId, values_from = score) %>%
        dplyr::filter(!is.na(M0), !is.na(.data[[v]]))
      p <- wilcox.test(w[[v]], w$M0, paired = TRUE)$p.value
      tibble::tibble(group1 = "M0", group2 = v, n_pairs = nrow(w), p = p,
                     p.label = format(signif(p, 2), scientific = FALSE),
                     y.position = ymax * (1 + 0.08 * i))
    }))
  }
  
  ## richness
  df = out %>%
    filter(index=="Chao1") %>%
    dplyr::select(-index) %>%
    droplevels() 
  
  df$visitId = factor(df$visitId, levels=c("M0","M2","M4","M6"))
  
  tests_chao1 = paired_tests(df)
  
  plot1 = ggboxplot(df, x = "visitId", y = "score") + 
    geom_line(aes(group = subjectId), colour = "#1b69a1", alpha = 0.3) + 
    stat_pvalue_manual(tests_chao1, label = "p.label", tip.length = 0.01) + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) + 
    expand_limits(y = 50) + # keeps the axis range the Kruskal-Wallis label (removed; test given in the legend) used to set
    ylab("Chao1 (richness)") +
    xlab("") +
    theme(legend.position="none") +
    ggtitle(category)
  
  ## diversity
  df = out %>%
    filter(index=="Shannon") %>%
    dplyr::select(-index) %>%
    droplevels() 
  
  df$visitId = factor(df$visitId, levels=c("M0","M2","M4","M6"))
  
  tests_shannon = paired_tests(df)
  
  plot2 = ggboxplot(df, x = "visitId", y = "score") + 
    geom_line(aes(group = subjectId), colour = "#1b69a1", alpha = 0.3) + 
    stat_pvalue_manual(tests_shannon, label = "p.label", tip.length = 0.01) + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) + 
    expand_limits(y = 0) + # keeps the axis range the Kruskal-Wallis label (removed; test given in the legend) used to set
    ylab("Shannon (diversity)") +
    xlab("") +
    theme(legend.position="none") +
    ggtitle("\n")
  
  ## combine
  
  #plot = plot1 + plot2 + plot_annotation(title = category)
  plot = plot1 + plot2
  
  # Get stats
  stats_chao1 <- out %>%
    filter(index == "Chao1") %>%
    group_by(visitId) %>%
    summarise(
      median = median(score, na.rm = TRUE),
      mean = mean(score, na.rm = TRUE),
      .groups = "drop"
    )
  
  stats_shannon <- out %>%
    filter(index == "Shannon") %>%
    group_by(visitId) %>%
    summarise(
      median = median(score, na.rm = TRUE),
      mean = mean(score, na.rm = TRUE),
      .groups = "drop"
    )
  
  # elements 1-4 unchanged; 5 = paired test results (per index, visit vs M0)
  tests = dplyr::bind_rows(Chao1 = tests_chao1, Shannon = tests_shannon, .id = "index")
  
  return(list(plot, stats_chao1, stats_shannon, out, tests))
  
}
