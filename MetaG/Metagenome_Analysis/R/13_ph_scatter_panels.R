# Figure: pH vs. CAZyme pseudo-genome counts, paneled by origin x substrate.
# Layout: "All [Origin]" column leftmost, dotted-line gap, then individual substrates.
# Y-axis label only on leftmost (All) panel per row. Boxes around each panel.
# Outputs to figures/13/with_ash/ and figures/13/without_ash/

suppressMessages({
  library(dplyr)
  library(tidyr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

all_cazy_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

stake_ph <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
  filter(metagenomics == "yes") %>%
  select(stake, pH)

ORIGINS <- c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass")
MAIN_SUBSTRATES <- list(
  "Plant Biomass"     = c("Cellulose", "Hemicellulose", "Lignin"),
  "Fungal Biomass"    = c("Chitin", "Glucans"),
  "Bacterial Biomass" = c("Peptidoglycan")
)

draw_ph_scatter <- function(ph_vals, pgc_vals, stand_types, stand_order,
                             main = "", ylab = "Pseudo-genome counts",
                             show_ylab = TRUE) {
  ok <- is.finite(ph_vals) & is.finite(pgc_vals)
  xf <- ph_vals[ok]
  yf <- pgc_vals[ok]
  cf <- STAND_COLORS[as.character(stand_types[ok])]

  if (sum(ok) < 4) { plot.new(); return(invisible(NULL)) }

  xlim      <- range(xf); xpad <- diff(xlim) * 0.08
  ylim      <- range(yf); ypad <- diff(ylim) * 0.18 + 1e-9
  plot_xlim <- xlim + c(-xpad, xpad)
  plot_ylim <- c(ylim[1] - ypad * 0.3, ylim[2] + ypad)

  fit  <- lm(yf ~ xf)
  xseq <- seq(plot_xlim[1], plot_xlim[2], length.out = 300)
  ci   <- predict(fit, newdata = data.frame(xf = xseq), interval = "confidence")

  r2   <- summary(fit)$r.squared
  pval <- summary(fit)$coefficients[2, 4]
  plab <- if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)

  sig      <- pval < 0.05
  line_col <- if (sig) "grey10" else "grey60"
  ci_alpha <- if (sig) 0.30     else 0.10

  plot(xf, yf,
       xlim = plot_xlim, ylim = plot_ylim,
       xaxs = "i", yaxs = "i",
       col  = cf, pch = 16, cex = 0.75,
       xlab = "Soil pH",
       ylab = if (show_ylab) ylab else "",
       yaxt = if (show_ylab) "s" else "s",
       main = main,
       bty  = "o", las = 1,
       cex.main = 0.85, cex.lab = 0.7, cex.axis = 0.65)

  polygon(c(xseq, rev(xseq)),
          c(ci[, "lwr"], rev(ci[, "upr"])),
          col = adjustcolor("grey40", alpha.f = ci_alpha), border = NA)
  abline(fit, col = line_col, lwd = 1.5)

  legend("topright",
         legend = c(sprintf("R²=%.3f", r2), plab),
         bty    = "n", cex = 0.55,
         text.col  = if (sig) "black" else "grey50",
         text.font = if (sig) 2L else 1L)

  invisible(NULL)
}

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash or elm")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "13", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order)) %>%
    mutate(stake = regmatches(sample, regexpr("[0-9]{2}-[0-9]{2}", sample))) %>%
    left_join(stake_ph, by = "stake")

  cat("Samples with pH (", sub_info$name, "):",
      sum(!is.na(unique(cazy_long_v2[, c("sample","pH")])$pH)), "of",
      n_distinct(cazy_long_v2$sample), "\n")

  origin_data <- cazy_long_v2 %>% filter(origin %in% ORIGINS)

  origin_data <- origin_data %>%
    rowwise() %>%
    mutate(substrate_panel = if (substrate %in% MAIN_SUBSTRATES[[origin]]) substrate else "Other") %>%
    ungroup()

  panel_cols_per_origin <- lapply(ORIGINS, function(o) {
    cols <- MAIN_SUBSTRATES[[o]]
    has_other <- any(origin_data$origin == o & origin_data$substrate_panel == "Other")
    if (has_other) cols <- c(cols, "Other")
    cols
  })
  names(panel_cols_per_origin) <- ORIGINS

  max_subcols <- max(lengths(panel_cols_per_origin))
  ncol_total  <- 1L + 1L + max_subcols  # All | gap | substrates...

  # Build layout: col 1 = All, col 2 = gap, cols 3+ = substrates.
  # Drawing order per row: All first, then substrates, then gap.
  panel_specs <- list()
  layout_mat  <- matrix(0L, nrow = length(ORIGINS), ncol = ncol_total)
  panel_idx   <- 1L

  for (r in seq_along(ORIGINS)) {
    o    <- ORIGINS[r]
    cols <- panel_cols_per_origin[[o]]

    layout_mat[r, 1]         <- panel_idx
    panel_specs[[panel_idx]] <- list(kind = "all", origin = o, label = paste("All", o))
    panel_idx <- panel_idx + 1L

    for (c in seq_along(cols)) {
      layout_mat[r, c + 2L]   <- panel_idx
      panel_specs[[panel_idx]] <- list(kind = "sub", origin = o, label = cols[c])
      panel_idx <- panel_idx + 1L
    }

    layout_mat[r, 2L]        <- panel_idx
    panel_specs[[panel_idx]] <- list(kind = "gap")
    panel_idx <- panel_idx + 1L
  }

  # Legend: first empty cell in substrate cols (3+) of rows 2+
  legend_panel_idx <- panel_idx
  legend_placed    <- FALSE
  for (r in 2:length(ORIGINS)) {
    for (c in 3:ncol_total) {
      if (layout_mat[r, c] == 0L && !legend_placed) {
        layout_mat[r, c] <- legend_panel_idx
        legend_placed    <- TRUE
      }
    }
  }

  col_widths <- c(1.2, 0.3, rep(1, max_subcols))

  open_png(file.path(out_dir, "13_ph_scatter_panels.png"),
           width_px = 230 * ncol_total, height_px = 280 * length(ORIGINS) + 200,
           res = plot_resolution)
  minimal_par(mar = c(4, 3.5, 2.5, 0.5))
  layout(layout_mat, widths = col_widths)

  for (spec in panel_specs) {
    if (spec$kind == "gap") {
      old_par <- par(mar = c(0, 0, 0, 0))
      plot.new()
      lines(c(0.5, 0.5), c(0, 1), lty = 3, col = "grey55", lwd = 1.0)
      par(old_par)
    } else if (spec$kind == "all") {
      d <- origin_data %>%
        filter(origin == spec$origin) %>%
        distinct(sample, family, stand_type, pH, count, orthodb_geo_mean) %>%
        group_by(sample, stand_type, pH) %>%
        summarise(raw_sum  = sum(count),
                  geo_mean = first(orthodb_geo_mean), .groups = "drop") %>%
        mutate(pgc = raw_sum / geo_mean)
      draw_ph_scatter(d$pH, d$pgc, d$stand_type, stand_order,
                      main = spec$label, show_ylab = TRUE)
    } else {
      d <- origin_data %>%
        filter(origin == spec$origin, substrate_panel == spec$label) %>%
        group_by(sample, stand_type, pH) %>%
        summarise(raw_sum  = sum(count),
                  geo_mean = first(orthodb_geo_mean), .groups = "drop") %>%
        mutate(pgc = raw_sum / geo_mean)
      draw_ph_scatter(d$pH, d$pgc, d$stand_type, stand_order,
                      main = spec$label, show_ylab = FALSE)
    }
  }

  if (legend_placed) {
    par(mar = c(1, 1, 1, 1))
    plot.new()
    legend("center",
           legend     = stand_order,
           col        = STAND_COLORS[stand_order],
           pch        = 16, pt.cex = 1.3,
           bty        = "n", cex = 0.90,
           title      = "Stand type",
           title.font = 2)
  }

  dev.off()
  cat("pH scatter figure written to", file.path(out_dir, "13_ph_scatter_panels.png"), "\n")
}
