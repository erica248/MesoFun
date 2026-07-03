# Heatmap of individual CAZy gene/family abundances, averaged across samples within
# each stand type, with rows grouped hierarchically by source (origin: plant/fungal/
# bacterial biomass) and functional category (compound: cellulose, hemicellulose, ...).
# Base R graphics, manually ordered (no clustering/dendrograms).

library(dplyr)
library(tidyr)
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))
abund_col <- abundance_col()
abund_lab <- abundance_label()

degr <- cazy_long %>% filter(origin != "Unclassified/other")

compound_order <- c("cellulose", "hemicellulose", "lignin", "chitin", "glucans", "peptidoglycan")
origin_order    <- c("Plant biomass", "Fungal biomass", "Bacterial biomass")

family_means <- degr %>%
  group_by(sample, stand_type, origin, compound, family_base) %>%
  summarise(value = sum(.data[[abund_col]]), .groups = "drop") %>%
  group_by(stand_type, origin, compound, family_base) %>%
  summarise(mean_value = mean(value), .groups = "drop")

wide <- family_means %>%
  pivot_wider(names_from = stand_type, values_from = mean_value, values_fill = 0) %>%
  mutate(origin = factor(origin, levels = origin_order),
         compound = factor(compound, levels = compound_order)) %>%
  arrange(origin, compound, family_base)

mat <- as.matrix(wide[, STAND_ORDER, drop = FALSE])
rownames(mat) <- wide$family_base

row_groups <- data.frame(origin = as.character(wide$origin), compound = as.character(wide$compound))
group_colors <- list(origin = ORIGIN_COLORS, compound = COMPOUND_COLORS)

open_png(file.path(FIG_DIR, "06_gene_abundance_heatmap.png"), width_px = 1300, height_px = 1700, res = plot_resolution * 2)
base_annotated_heatmap(mat, row_groups, group_colors,
                        value_label = abund_lab,
                        main = "Mean CAZyme family abundance by stand type")
dev.off()

cat("Gene abundance heatmap written to", FIG_DIR, "\n")
