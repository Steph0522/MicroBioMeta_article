source("1.load_data.R")


metadata_meta$OM <- metadata_meta$MO  # organic matter, labelled OM as in the caption
env_vars_meta <- c("pH", "OM", "N", "P", "K")

env_meta <- metadata_meta %>%
  dplyr::select(SAMPLEID, all_of(env_vars_meta)) %>%
  tibble::column_to_rownames("SAMPLEID")


corr_genus <- corr_env_abund_plot(table = table_meta,
                                  env_data = env_meta,
                                  metadata = metadata_meta,
                                  taxonomy_db = "Kraken2",
                                  level = "genus",
                                  method = "spearman",
                                  p_adjust_method = "BH",
                                  pval_threshold = 0.05,
                                  show_labels = FALSE,
                                  save_table = TRUE,
                                  table_filename = corr_file <- tempfile(fileext = ".txt"))

# r with BH-adjusted significance: * < 0.05, ** < 0.01, *** < 0.001
corr_p <- read.delim(corr_file)
corr_genus$data$p_adj <- corr_p$p_adj[match(
  paste(corr_genus$data$Taxon, corr_genus$data$Environmental),
  paste(corr_p$Taxon, corr_p$Variable))]
corr_genus$data$lab <- paste0(round(corr_genus$data$Correlation, 2),
                              as.character(cut(corr_genus$data$p_adj,
                                               c(-Inf, 0.001, 0.01, 0.05, Inf),
                                               c("***", "**", "*", ""))))
corr_genus <- corr_genus +
  ggplot2::geom_text(ggplot2::aes(label = lab), size = 2.6, color = "black") +
  ggplot2::labs(caption = "Spearman r; * p < 0.05, ** p < 0.01, *** p < 0.001 (BH-adjusted)")

set.seed(123)
rda_meta <- cca_rda_biplot(table = table_meta,
                           env_data = env_meta,
                           metadata = metadata_meta,
                           env_vars = env_vars_meta,
                           analysis = "RDA",
                           show_all_env_vectors = TRUE,
                           group_col = "Polygon",
                           scale_arrows = 1,
                           title = NULL)

env_fig <- cowplot::plot_grid(rda_meta, corr_genus, labels = "AUTO",
                              nrow = 1, rel_widths = c(1, 1.15))

ggsave("plots/environmental.png", env_fig,
       width = 13, height = 6.5, units = "in", dpi = 300, bg = "white")


