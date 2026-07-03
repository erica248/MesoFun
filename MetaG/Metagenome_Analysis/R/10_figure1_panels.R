# Figure 1: paneled crossbar plot of CAZyme counts by origin x substrate.
# 3 rows (Plant/Fungal/Bacterial biomass) x that origin's substrate columns, a blank
# divider gap, then one "All <origin> biomass" summary column. Stand types pine/oak/
# mixed only (ash/elm excluded). Each panel: a thick crossbar at the group mean count
# (not a bar from zero — like ggplot2's stat_summary(fun = mean, geom = "crossbar")),
# jittered raw points, and significance letters from a zero-inflated negative
# binomial GLM + Tukey-adjusted pairwise post-hoc (glmm_nb_cld(), utils_stats.R).
#
# Multi-mapped families (e.g. AA9 -> Plant/Cellulose AND Plant/Lignin) are counted in
# every substrate panel they're tagged with (cazy_long_v2's join already expanded
# them). The "All <origin>" column instead sums each *distinct* family once, so it
# isn't inflated by that multi-mapping.

suppressMessages({
  library(dplyr)
  library(tidyr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_stats.R")

cazy_long_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS) %>%
  filter(stand_type %in% STAND_ORDER_V2) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER_V2))

ORIGINS <- c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass")
MAIN_SUBSTRATES <- list(
  "Plant Biomass"     = c("Cellulose", "Hemicellulose", "Lignin"),
  "Fungal Biomass"    = c("Chitin", "Glucans"),
  "Bacterial Biomass" = c("Peptidoglycan")
)

origin_data <- cazy_long_v2 %>% filter(origin %in% ORIGINS)

# collapse substrates outside each origin's main list into "Other"
origin_data <- origin_data %>%
  rowwise() %>%
  mutate(substrate_panel = if (substrate %in% MAIN_SUBSTRATES[[origin]]) substrate else "Other") %>%
  ungroup()

# does this origin actually have any "Other"-tagged data?
panel_cols_per_origin <- lapply(ORIGINS, function(o) {
  cols <- MAIN_SUBSTRATES[[o]]
  has_other <- any(origin_data$origin == o & origin_data$substrate_panel == "Other")
  if (has_other) cols <- c(cols, "Other")
  cols
})
names(panel_cols_per_origin) <- ORIGINS

max_subcols <- max(lengths(panel_cols_per_origin))
ncol_total <- max_subcols + 2  # + 1 gap column + 1 "All" column

# --- build panel spec list (row-major order matches layout() numbering) ---
panel_specs <- list()
layout_mat <- matrix(0, nrow = length(ORIGINS), ncol = ncol_total)
panel_idx <- 1
for (r in seq_along(ORIGINS)) {
  o <- ORIGINS[r]
  cols <- panel_cols_per_origin[[o]]
  for (c in seq_along(cols)) {
    layout_mat[r, c] <- panel_idx
    panel_specs[[panel_idx]] <- list(origin = o, label = cols[c], is_all = FALSE)
    panel_idx <- panel_idx + 1
  }
  layout_mat[r, ncol_total] <- panel_idx
  panel_specs[[panel_idx]] <- list(origin = o, label = paste("All", o), is_all = TRUE)
  panel_idx <- panel_idx + 1
}

col_widths <- c(rep(1, max_subcols), 0.4, 1.2)

open_png(file.path(FIG_DIR, "10_figure1_panels.png"),
         width_px = 230 * ncol_total, height_px = 280 * length(ORIGINS) + 200, res = plot_resolution)
minimal_par(mar = c(5, 4, 2.5, 1))
layout(layout_mat, widths = col_widths)

for (spec in panel_specs) {
  if (spec$is_all) {
    # distinct (sample, family) within this origin, summed once per family per sample
    d <- origin_data %>%
      filter(origin == spec$origin) %>%
      distinct(sample, family, stand_type, count) %>%
      group_by(sample, stand_type) %>%
      summarise(value = sum(count), .groups = "drop")
  } else {
    d <- origin_data %>%
      filter(origin == spec$origin, substrate_panel == spec$label) %>%
      group_by(sample, stand_type) %>%
      summarise(value = sum(count), .groups = "drop")
  }
  stat <- glmm_nb_cld(d$value, d$stand_type, STAND_ORDER_V2)
  if (!stat$converged) {
    cat("WARNING: model failed to converge for panel:", spec$origin, "/", spec$label, "\n")
  } else if (stat$model_type != "nbinom2+zi") {
    cat("NOTE: panel", spec$origin, "/", spec$label, "fell back to", stat$model_type, "(no zero-inflation term)\n")
  }
  mean_crossbar_panel(d$value, d$stand_type, STAND_COLORS, STAND_ORDER_V2,
                       ylab = "Raw read-pair count", main = spec$label,
                       letters = if (stat$converged) stat$letters else NULL)
}

dev.off()
cat("Figure 1 written to", file.path(FIG_DIR, "10_figure1_panels.png"), "\n")
