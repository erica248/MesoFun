# Relative abundance of biomass-degradation CAZyme families/categories by stand type.
# Base R graphics. Two resolutions (compound-level totals and origin-level totals) +
# unclassified. The per-family-by-category figure is intentionally omitted.
# Outputs to figures/03/with_ash/ and figures/03/without_ash/

library(dplyr)
library(tidyr)
source("R/00_config.R")
source("R/utils_base_plots.R")

all_cazy <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))

abund_col <- abundance_col()
abund_lab <- abundance_label()

compound_order <- c("cellulose", "hemicellulose", "lignin", "chitin", "glucans", "peptidoglycan")

ash_subsets <- list(
  list(name = "with_ash",    stands = STAND_ORDER),
  list(name = "without_ash", stands = setdiff(STAND_ORDER, "ash or elm"))
)

for (sub in ash_subsets) {
  stand_order <- sub$stands
  out_dir     <- file.path(FIG_DIR, "03", sub$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long <- all_cazy %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  degr <- cazy_long %>% filter(origin != "Unclassified/other")

  # --- 1. compound-level totals (all families in that compound, summed per sample) ---
  compound_by_sample <- degr %>%
    group_by(sample, stand_type, origin, compound) %>%
    summarise(value = sum(.data[[abund_col]]), .groups = "drop")

  co <- intersect(compound_order, unique(compound_by_sample$compound))

  open_png(file.path(out_dir, "03_compound_abundance_by_standtype.png"), width_px = 1200, height_px = 800)
  minimal_par(mfrow = c(2, 3), mar = c(5, 4.5, 2.5, 1.5))
  for (cp in co) {
    d <- compound_by_sample %>% filter(compound == cp)
    box_panel(d$value, d$stand_type, STAND_COLORS, stand_order, ylab = abund_lab, main = cp)
  }
  dev.off()

  # --- 2. origin-level totals (Plant / Fungal / Bacterial biomass) ---
  origin_by_sample <- degr %>%
    group_by(sample, stand_type, origin) %>%
    summarise(value = sum(.data[[abund_col]]), .groups = "drop")

  origin_order <- intersect(c("Plant biomass", "Fungal biomass", "Bacterial biomass"), unique(origin_by_sample$origin))

  open_png(file.path(out_dir, "03_origin_abundance_by_standtype.png"), width_px = 1100, height_px = 450)
  minimal_par(mfrow = c(1, 3), mar = c(5, 4.5, 2.5, 1.5))
  for (o in origin_order) {
    d <- origin_by_sample %>% filter(origin == o)
    box_panel(d$value, d$stand_type, STAND_COLORS, stand_order, ylab = abund_lab, main = o)
  }
  dev.off()

  # --- 3. Unclassified/other kept separately for transparency ---
  unclassified_total <- cazy_long %>%
    filter(origin == "Unclassified/other") %>%
    group_by(sample, stand_type) %>%
    summarise(value = sum(.data[[abund_col]]), .groups = "drop")

  open_png(file.path(out_dir, "03_unclassified_by_standtype.png"), width_px = 500, height_px = 450)
  minimal_par(mar = c(5, 4.5, 2.5, 1.5))
  box_panel(unclassified_total$value, unclassified_total$stand_type, STAND_COLORS, stand_order,
            ylab = abund_lab, main = "Unclassified/other CAZy families")
  dev.off()

  cat("Category abundance figures written to", out_dir, "\n")
}
