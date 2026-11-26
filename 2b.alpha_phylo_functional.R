source("1.load_data.R")

# Phylogenetic and functional Hill numbers (alpha) for the microeukaryotic (18S rRNA) metabarcoding dataset.
# Same call as the taxonomic panels A-I of the alpha figure (2.alpha.R); only `diversity` and its input change.
# Tree: QIIME2 align-to-tree-mafft-fasttree. Traits: EC numbers predicted per ASV with PICRUSt2 (predictions, not measurements).
# Both ship with the package (inst/extdata), as in the hill_diversity vignette.

tree_fungi <- ape::read.tree(system.file("extdata", "tree_fungi.nwk", package = "MicroBioMeta"))
traits_fungi <- read.delim(system.file("extdata", "traits_fungi.txt", package = "MicroBioMeta"),
                           row.names = 1, check.names = FALSE)
cat("ASVs in table:", nrow(table_fung), "| in tree:", sum(rownames(table_fung) %in% tree_fungi$tip.label),
    "| in traits:", sum(rownames(table_fung) %in% rownames(traits_fungi)), "\n")

cols_trt <- c(TC = "#CC6677", TD = "#332288", TED = "#999933")
hill_fig <- function(diversity, labels, file) {
  extra <- switch(diversity, taxonomic = list(), phylogenetic = list(tree = tree_fungi),
                  functional = list(traits = traits_fungi))
  do.call(alpha_hill_plot, c(list(table = table_fung, metadata = metadata_fungi, x_col = "Treatment",
                                  fill_col = "Treatment", group_colors = cols_trt, facet_by = "Source",
                                  facet_orientation = "horizontal", panel_labels = labels, free_y = TRUE,
                                  stat = "kruskal.test", show_legend = FALSE, diversity = diversity,
                                  save_table = TRUE, table_filename = file), extra))
}

f_tax <- tempfile(fileext = ".txt"); f_phy <- tempfile(fileext = ".txt"); f_fun <- tempfile(fileext = ".txt")
invisible(hill_fig("taxonomic", LETTERS[1:9], f_tax))   # only for the comparison table below
a_phy <- hill_fig("phylogenetic", LETTERS[1:9], f_phy)
a_fun <- hill_fig("functional", LETTERS[10:18], f_fun)

block_title <- function(txt) {
  cowplot::ggdraw() + cowplot::draw_label(txt, fontfamily = "serif", fontface = "bold", size = 16)
}
alpha_pf <- cowplot::plot_grid(
  cowplot::plot_grid(block_title("Phylogenetic Hill numbers"), a_phy, ncol = 1, rel_heights = c(0.05, 1)),
  cowplot::plot_grid(block_title("Functional Hill numbers"), a_fun, ncol = 1, rel_heights = c(0.05, 1)),
  nrow = 1)
ggsave("plots/alpha_phylo_functional_supp.png", alpha_pf, width = 18, height = 9,
       units = "in", dpi = 300, bg = "white")

# Do phylogenetic and functional diversity show the same treatment effects as taxonomic diversity?
# Kruskal-Wallis of treatment within each compartment and order q (as in the figure).
# The saved table has q0, q1, q2 plus the metadata columns.
leer <- function(f, tipo) {
  read.delim(f, check.names = FALSE) |>
    select(q0, q1, q2, Treatment, Source) |>
    pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "valor") |>
    mutate(diversity = tipo, Treatment = factor(Treatment, levels = c("TC", "TD", "TED")))
}
hill <- bind_rows(leer(f_tax, "taxonomic"), leer(f_phy, "phylogenetic"), leer(f_fun, "functional"))
comparacion <- hill |>
  group_by(diversity, Source, q) |>
  summarise(p_kruskal = kruskal.test(valor ~ Treatment)$p.value,
            mayor = names(which.max(tapply(valor, Treatment, median))), .groups = "drop") |>
  pivot_wider(names_from = diversity, values_from = c(p_kruskal, mayor))
print(comparacion, width = Inf)
write.csv(comparacion, "plots/alpha_phylo_functional_kruskal.csv", row.names = FALSE)
