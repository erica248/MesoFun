# Publication-ready heatmap of all CAZy families with >= 20 total hits (broad
# screen, not restricted to the plant/fungal/bacterial biomass-degradation subset),
# mean abundance by stand type. Rows grouped by CAZy class (GH/AA/CE/PL/CBM/GT),
# annotated by origin/compound where known. Cells carry compact-letter-display
# significance groups from 07_broad_cazyme_stats.R (Kruskal-Wallis + Dunn's post-hoc).

library(dplyr)
library(tidyr)
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))
results <- readRDS(file.path(DATA_DIR, "broad_cazyme_results.rds"))

abund_col <- abundance_col()
abund_lab <- abundance_label()

keep_families <- results$family
filtered <- cazy_long %>% filter(family %in% keep_families)

# --- mean abundance per family per stand type ---
family_means <- filtered %>%
  group_by(sample, stand_type, family) %>%
  summarise(value = sum(.data[[abund_col]]), .groups = "drop") %>%
  group_by(stand_type, family) %>%
  summarise(mean_value = mean(value), .groups = "drop") %>%
  pivot_wider(names_from = stand_type, values_from = mean_value, values_fill = 0)

class_order <- c("GH", "AA", "CE", "PL", "CBM", "GT")
origin_order <- c("Plant biomass", "Fungal biomass", "Bacterial biomass", "Unclassified/other")
compound_order <- c("cellulose", "hemicellulose", "lignin", "chitin", "glucans", "peptidoglycan", "Unclassified/other")

row_order <- results %>%
  mutate(
    cazy_class = factor(cazy_class, levels = class_order),
    origin = factor(origin, levels = origin_order),
    compound = factor(compound, levels = compound_order)
  ) %>%
  arrange(cazy_class, origin, compound, family)

mat <- family_means %>% filter(family %in% row_order$family)
mat <- mat[match(row_order$family, mat$family), ]
mat_vals <- as.matrix(mat[, STAND_ORDER, drop = FALSE])
rownames(mat_vals) <- mat$family

row_groups <- data.frame(
  class = as.character(row_order$cazy_class),
  origin = as.character(row_order$origin),
  compound = as.character(row_order$compound)
)
group_colors <- list(class = CLASS_COLORS, origin = ORIGIN_COLORS, compound = COMPOUND_COLORS)

# --- significance letters, only for families significant at raw p < 0.05 (see
# 07_broad_cazyme_stats.R — nothing survives BH correction at this sample size, so
# these are uncorrected/exploratory; BH q-values are in 07_broad_cazyme_results.csv) ---
cell_labels <- matrix("", nrow = nrow(mat_vals), ncol = ncol(mat_vals),
                       dimnames = list(rownames(mat_vals), colnames(mat_vals)))
sig_rows <- row_order$family[row_order$significant_kw]
for (fam in sig_rows) {
  for (st in STAND_ORDER) {
    col_name <- paste0("letter_", st)
    if (col_name %in% names(row_order)) {
      letter <- row_order[[col_name]][row_order$family == fam]
      if (length(letter) == 1 && !is.na(letter)) cell_labels[fam, st] <- letter
    }
  }
}

n_rows <- nrow(mat_vals)
open_png(file.path(FIG_DIR, "08_broad_cazyme_heatmap.png"),
         width_px = 1500, height_px = max(1700, n_rows * 55), res = plot_resolution)
base_annotated_heatmap(mat_vals, row_groups, group_colors,
                        col_palette = viridisLite::viridis(100),
                        value_label = abund_lab,
                        main = paste0("CAZy family abundance by stand type (n=", n_rows,
                                       " families with ≥20 total hits)"),
                        cell_labels = cell_labels, cell_label_cex = 0.55, cex_row = 0.55)
dev.off()

cat("Broad CAZyme heatmap written to", file.path(FIG_DIR, "08_broad_cazyme_heatmap.png"), "\n")
cat("Rows with significance letters (raw p<0.05):", length(sig_rows), "of", n_rows, "\n")
