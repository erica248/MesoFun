# Descriptive composition: CAZy class breakdown by sample / stand type. Base R graphics.
# Outputs to figures/02/with_ash/ and figures/02/without_ash/

library(dplyr)
library(tidyr)
library(stringr)
source("R/00_config.R")
source("R/utils_base_plots.R")

all_cazy <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(cazy_class = str_extract(family_base, "^[A-Z]+"))

abund_col <- abundance_col()
abund_lab <- abundance_label()

class_levels <- intersect(names(CLASS_COLORS), unique(all_cazy$cazy_class))

ash_subsets <- list(
  list(name = "with_ash",    stands = STAND_ORDER),
  list(name = "without_ash", stands = setdiff(STAND_ORDER, "ash or elm"))
)

for (sub in ash_subsets) {
  stand_order <- sub$stands
  out_dir     <- file.path(FIG_DIR, "02", sub$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long <- all_cazy %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  # --- build one sample x class matrix ---
  class_by_sample_wide <- cazy_long %>%
    group_by(sample, stand_type, cazy_class) %>%
    summarise(value = sum(.data[[abund_col]]), .groups = "drop") %>%
    pivot_wider(names_from = cazy_class, values_from = value, values_fill = 0)
  for (cl in class_levels) if (!cl %in% names(class_by_sample_wide)) class_by_sample_wide[[cl]] <- 0

  # --- per-sample class composition, one panel per stand type ---
  open_png(file.path(out_dir, "02_class_composition_by_sample.png"), width_px = 1400, height_px = 500)
  minimal_par(mfrow = c(1, length(stand_order)), oma = c(4, 5, 3, 6), mar = c(1, 1, 2, 0.5))
  for (st in stand_order) {
    d <- class_by_sample_wide[class_by_sample_wide$stand_type == st, ]
    mat <- as.matrix(d[, class_levels, drop = FALSE])
    rownames(mat) <- d$sample
    barplot(t(mat), beside = FALSE, col = CLASS_COLORS[class_levels], border = NA,
            names.arg = rep("", nrow(mat)), main = st, cex.main = 0.9, axes = (st == stand_order[1]))
  }
  mtext(abund_lab, side = 2, outer = TRUE, line = 3, las = 0)
  mtext("Sample", side = 1, outer = TRUE, line = 1)
  legend(x = par("usr")[2] * 1.15, y = par("usr")[4], legend = class_levels, fill = CLASS_COLORS[class_levels],
         bty = "n", cex = 0.8, xpd = NA)
  dev.off()

  # --- mean class composition by stand type (stacked bar) ---
  class_by_stand <- class_by_sample_wide %>%
    group_by(stand_type) %>%
    summarise(across(all_of(class_levels), mean), .groups = "drop")
  mat_stand <- as.matrix(class_by_stand[, class_levels, drop = FALSE])
  rownames(mat_stand) <- as.character(class_by_stand$stand_type)
  mat_stand <- mat_stand[stand_order, , drop = FALSE]

  open_png(file.path(out_dir, "02_class_composition_by_standtype.png"), width_px = 700, height_px = 500)
  minimal_par(mar = c(5, 4, 3, 8))
  bp <- barplot(t(mat_stand), beside = FALSE, col = CLASS_COLORS[class_levels], border = NA,
                ylab = paste("Mean", abund_lab), main = "Mean CAZy class composition by stand type",
                cex.main = 0.95, las = 1, names.arg = rep("", length(stand_order)))
  text(x = bp, y = par("usr")[3] - 0.04 * diff(par("usr")[3:4]),
       labels = stand_order, srt = 30, adj = c(1, 1), xpd = NA, cex = 0.85)
  legend(x = par("usr")[2] * 1.05, y = par("usr")[4], legend = class_levels, fill = CLASS_COLORS[class_levels],
         bty = "n", cex = 0.85, xpd = NA)
  dev.off()

  # --- top 15 families overall ---
  top_overall <- cazy_long %>%
    group_by(family) %>%
    summarise(total = sum(.data[[abund_col]]), .groups = "drop") %>%
    arrange(desc(total)) %>%
    slice_head(n = 15) %>%
    arrange(total)

  open_png(file.path(out_dir, "02_top_families_overall.png"), width_px = 700, height_px = 500)
  minimal_par(mar = c(4, 5, 3, 1))
  barplot(top_overall$total, names.arg = top_overall$family, horiz = TRUE, col = "steelblue", border = NA,
          las = 1, cex.names = 0.8, xlab = paste("Total", abund_lab), main = "Top 15 CAZy families overall")
  dev.off()

  # --- top 10 families per stand type ---
  top_by_stand <- cazy_long %>%
    group_by(stand_type, family) %>%
    summarise(total = sum(.data[[abund_col]]), .groups = "drop")

  open_png(file.path(out_dir, "02_top_families_by_standtype.png"), width_px = 1000, height_px = 700)
  minimal_par(mfrow = c(ceiling(length(stand_order) / 2), 2), mar = c(4, 5, 2.5, 1))
  for (st in stand_order) {
    d <- top_by_stand %>% filter(stand_type == st) %>% arrange(desc(total)) %>% slice_head(n = 10) %>% arrange(total)
    barplot(d$total, names.arg = d$family, horiz = TRUE, col = as.character(STAND_COLORS[st]), border = NA,
            las = 1, cex.names = 0.75, xlab = paste("Total", abund_lab), main = st, cex.main = 0.95)
  }
  dev.off()

  cat("Composition figures written to", out_dir, "\n")
}
