#!/usr/bin/env Rscript
# scatter_fb_ratio_crossbar.R
# Mean-crossbar plot of fungal:bacterial CAZyme log-ratio by stand type,
# in the same panel layout as 10_figure1_panels.R:
#   Rows  = origins (Plant Biomass, Fungal Biomass, Bacterial Biomass)
#   Cols  = "All [Origin]" | dotted gap | substrate sub-panels
# Uses gaussian_cld for CLD letters (log-ratios are continuous/approx. normal).
# Output: figures/scatter_fb_ratio/{with_ash,without_ash}/fb_ratio_crossbar.png
#
# Run after scatter_fb_ratio_am.R (shares the same output directory).

suppressMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_stats.R")

PROJECT_DIR <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun"
RATIO_DIR   <- file.path(PROJECT_DIR,
                "MetaG/CAZy_readMapping_data/data/cazy_ratios")
OUT_DIR     <- file.path(FIG_DIR, "scatter_fb_ratio")

# ── Load & recode ratio files ─────────────────────────────────────────────────
recode_st <- function(df)
  mutate(df, stand_type = if_else(stand_type == "ash or elm", "ash", stand_type))

by_origin <- recode_st(read_tsv(file.path(RATIO_DIR, "ratio_by_origin.tsv"),
                                 show_col_types = FALSE))
by_sub    <- recode_st(read_tsv(file.path(RATIO_DIR, "ratio_by_substrate.tsv"),
                                 show_col_types = FALSE))

# ── Panel layout (mirrors 10_figure1_panels.R) ────────────────────────────────
ORIGINS <- c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass")
MAIN_SUBSTRATES <- list(
  "Plant Biomass"     = c("Cellulose", "Hemicellulose", "Lignin"),
  "Fungal Biomass"    = c("Chitin", "Glucans"),
  "Bacterial Biomass" = c("Peptidoglycan")
)

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash")),
  list(name = "without_ash", stands = STAND_ORDER_V2)   # pine, oak, mixed
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  sub_dir     <- file.path(OUT_DIR, sub_info$name)
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)

  # Filter to this subset's stand types
  origin_d <- by_origin %>% filter(stand_type %in% stand_order)
  sub_d    <- by_sub    %>% filter(stand_type %in% stand_order)

  # ── Build layout matrix (same logic as script 10) ─────────────────────────
  max_subcols <- max(lengths(MAIN_SUBSTRATES))
  ncol_total  <- 1L + 1L + max_subcols   # All | gap | substrates

  panel_specs <- list()
  layout_mat  <- matrix(0L, nrow = length(ORIGINS), ncol = ncol_total)
  panel_idx   <- 1L

  for (r in seq_along(ORIGINS)) {
    o    <- ORIGINS[r]
    cols <- MAIN_SUBSTRATES[[o]]

    layout_mat[r, 1]          <- panel_idx
    panel_specs[[panel_idx]]  <- list(kind = "all", origin = o,
                                      label = paste("All", o))
    panel_idx <- panel_idx + 1L

    for (c in seq_along(cols)) {
      layout_mat[r, c + 2L]    <- panel_idx
      panel_specs[[panel_idx]] <- list(kind = "sub", origin = o, substrate = cols[c])
      panel_idx <- panel_idx + 1L
    }

    layout_mat[r, 2L]         <- panel_idx
    panel_specs[[panel_idx]]  <- list(kind = "gap")
    panel_idx <- panel_idx + 1L
  }

  col_widths <- c(1.2, 0.3, rep(1, max_subcols))

  # ── Global y-limits across all panels ────────────────────────────────────
  all_vals <- c(origin_d$log_ratio, sub_d$log_ratio)
  yrange   <- range(all_vals, na.rm = TRUE)
  ypad     <- diff(yrange) * 0.18
  gylim    <- c(yrange[1] - ypad * 0.3, yrange[2] + ypad)

  # ── Open device ──────────────────────────────────────────────────────────
  out_png <- file.path(sub_dir, "fb_ratio_crossbar.png")
  open_png(out_png,
           width_px  = 230 * ncol_total,
           height_px = 280 * length(ORIGINS) + 200,
           res       = plot_resolution)
  minimal_par(mar = c(5, 4, 2.5, 1))
  layout(layout_mat, widths = col_widths)

  for (spec in panel_specs) {
    if (spec$kind == "gap") {
      old_par <- par(mar = c(0, 0, 0, 0))
      plot.new()
      lines(c(0.5, 0.5), c(0, 1), lty = 3, col = "grey55", lwd = 1.0)
      par(old_par)

    } else {
      # Pull the right slice of data
      d <- if (spec$kind == "all") {
        origin_d %>% filter(origin == spec$origin)
      } else {
        sub_d %>% filter(substrate == spec$substrate)
      }

      is_left <- (spec$kind == "all")
      main_lbl <- if (spec$kind == "all") spec$label else spec$substrate

      if (nrow(d) < 4 || length(unique(d$stand_type)) < 2) {
        plot.new()
        mtext(main_lbl, side = 3, line = 0.3, cex = 0.80, font = 2)
        next
      }

      stat <- gaussian_cld(d$log_ratio, d$stand_type, stand_order)

      # Override y-limits inside mean_crossbar_panel by scaling bar_height to
      # global range; pass global ylim via a temporary par() trick — instead,
      # we just pass bar_height and rely on the panel's internal ylim being
      # driven by the actual values (which share the global range).
      mean_crossbar_panel(
        values     = d$log_ratio,
        groups     = d$stand_type,
        col_lookup = STAND_COLORS,
        stand_order = stand_order,
        ylab       = if (is_left) "log(F:B CAZyme ratio)" else "",
        main       = main_lbl,
        letters    = if (stat$converged) stat$letters else NULL,
        bar_height = diff(yrange) * 0.025
      )
    }
  }

  dev.off()
  cat("Wrote:", out_png, "\n")
}

cat("Done.\n")
