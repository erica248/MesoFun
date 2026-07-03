# Relative abundance of biomass-degradation CAZyme families/categories by stand type.
# Base R graphics. Three resolutions, all using families in data/cazy_category_lookup.csv:
#   1. individual family, grouped by compound -> origin
#   2. compound-level totals (e.g. all cellulose-degrading families summed)
#   3. origin-level totals (Plant/Fungal/Bacterial biomass)

library(dplyr)
library(tidyr)
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))
abund_col <- abundance_col()
abund_lab <- abundance_label()

degr <- cazy_long %>% filter(origin != "Unclassified/other")

# --- 1. individual family, grouped by origin -> compound, faceted per compound ---
family_by_stand <- degr %>%
  group_by(sample, stand_type, origin, compound, family_base) %>%
  summarise(value = sum(.data[[abund_col]]), .groups = "drop") %>%
  group_by(stand_type, origin, compound, family_base) %>%
  summarise(mean_value = mean(value), .groups = "drop")

compound_order <- c("cellulose", "hemicellulose", "lignin", "chitin", "glucans", "peptidoglycan")
compound_order <- intersect(compound_order, unique(family_by_stand$compound))

open_png(file.path(FIG_DIR, "03_family_abundance_by_category.png"), width_px = 1500, height_px = 1700)
minimal_par(mfrow = c(3, 2), mar = c(4, 6, 3, 1))
for (cp in compound_order) {
  d <- family_by_stand %>% filter(compound == cp) %>%
    pivot_wider(names_from = stand_type, values_from = mean_value, values_fill = 0)
  mat <- as.matrix(d[, STAND_ORDER, drop = FALSE])
  rownames(mat) <- d$family_base
  mat <- mat[order(rownames(mat), decreasing = TRUE), , drop = FALSE]
  origin_name <- unique(d$origin)
  barplot(t(mat), beside = TRUE, horiz = TRUE, col = STAND_COLORS[STAND_ORDER], border = NA,
          las = 1, cex.names = 0.65, xlab = paste("Mean", abund_lab),
          main = paste0(cp, "  (", origin_name, ")"), cex.main = 0.9)
}
dev.off()

# --- 2. compound-level totals (all families in that compound, summed per sample) ---
compound_by_sample <- degr %>%
  group_by(sample, stand_type, origin, compound) %>%
  summarise(value = sum(.data[[abund_col]]), .groups = "drop")

open_png(file.path(FIG_DIR, "03_compound_abundance_by_standtype.png"), width_px = 1200, height_px = 800)
minimal_par(mfrow = c(2, 3), mar = c(5, 4.5, 2.5, 1.5))
for (cp in compound_order) {
  d <- compound_by_sample %>% filter(compound == cp)
  box_panel(d$value, d$stand_type, STAND_COLORS, STAND_ORDER, ylab = abund_lab, main = cp)
}
dev.off()

# --- 3. origin-level totals (Plant / Fungal / Bacterial biomass) ---
origin_by_sample <- degr %>%
  group_by(sample, stand_type, origin) %>%
  summarise(value = sum(.data[[abund_col]]), .groups = "drop")

origin_order <- intersect(c("Plant biomass", "Fungal biomass", "Bacterial biomass"), unique(origin_by_sample$origin))

open_png(file.path(FIG_DIR, "03_origin_abundance_by_standtype.png"), width_px = 1100, height_px = 450)
minimal_par(mfrow = c(1, 3), mar = c(5, 4.5, 2.5, 1.5))
for (o in origin_order) {
  d <- origin_by_sample %>% filter(origin == o)
  box_panel(d$value, d$stand_type, STAND_COLORS, STAND_ORDER, ylab = abund_lab, main = o)
}
dev.off()

# --- "Unclassified/other" kept separately for transparency ---
unclassified_total <- cazy_long %>%
  filter(origin == "Unclassified/other") %>%
  group_by(sample, stand_type) %>%
  summarise(value = sum(.data[[abund_col]]), .groups = "drop")

open_png(file.path(FIG_DIR, "03_unclassified_by_standtype.png"), width_px = 500, height_px = 450)
minimal_par(mar = c(5, 4.5, 2.5, 1.5))
box_panel(unclassified_total$value, unclassified_total$stand_type, STAND_COLORS, STAND_ORDER,
          ylab = abund_lab, main = "Unclassified/other CAZy families")
dev.off()

cat("Category abundance figures written to", FIG_DIR, "\n")
