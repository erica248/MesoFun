# Figure 15: Diagnostic scatter plots of tree basal area (Pine, Oak, Maple) vs
# soil abiotic variables (pH, C:N ratio). Reveals collinearity between stand
# composition and soil chemistry.
# Layout: 2 rows (pH, C:N) x 3 cols (Pine/Oak/Maple BA) + legend column.
# Outputs to figures/15/with_ash/ and figures/15/without_ash/

suppressMessages({
  library(dplyr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

stake_all <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
  filter(metagenomics == "yes")

pine_cols  <- intersect(c("PIST", "PIRE", "PIGL"),         names(stake_all))
oak_cols   <- intersect(c("QUXX", "QUMA", "QURU"),         names(stake_all))
maple_cols <- intersect(c("ACSA", "ACRU", "ACSP", "ACXX"), names(stake_all))
stake_all$pine_ba  <- rowSums(stake_all[, pine_cols,  drop = FALSE], na.rm = TRUE)
stake_all$oak_ba   <- rowSums(stake_all[, oak_cols,   drop = FALSE], na.rm = TRUE)
stake_all$maple_ba <- rowSums(stake_all[, maple_cols, drop = FALSE], na.rm = TRUE)
cat("Pine BA species: ",  paste(pine_cols,  collapse = ", "), "\n")
cat("Oak BA species: ",   paste(oak_cols,   collapse = ", "), "\n")
cat("Maple BA species: ", paste(maple_cols, collapse = ", "), "\n")

BA_VARS   <- c("pine_ba",        "oak_ba",        "maple_ba")
BA_LABELS <- c("pine_ba"  = "Pine BA (cm²/m²)",
               "oak_ba"   = "Oak BA (cm²/m²)",
               "maple_ba" = "Maple BA (cm²/m²)")
Y_VARS    <- c("pH",             "CN_ratio")
Y_LABELS  <- c("pH" = "Soil pH", "CN_ratio" = "C:N ratio")

draw_ba_scatter <- function(x_vals, y_vals, stand_types,
                             xlab = "", ylab = "", main = "") {
  ok <- is.finite(x_vals) & is.finite(y_vals)
  xf <- x_vals[ok]; yf <- y_vals[ok]
  cf <- STAND_COLORS[as.character(stand_types[ok])]

  if (sum(ok) < 4) { plot.new(); return(invisible(NULL)) }

  xlim <- range(xf); xpad <- diff(xlim) * 0.08 + 0.01
  ylim <- range(yf); ypad <- diff(ylim) * 0.18 + 1e-9
  plot_xlim <- xlim + c(-xpad, xpad)
  plot_ylim <- c(ylim[1] - ypad * 0.3, ylim[2] + ypad)

  fit  <- lm(yf ~ xf)
  xseq <- seq(plot_xlim[1], plot_xlim[2], length.out = 300)
  ci   <- predict(fit, newdata = data.frame(xf = xseq), interval = "confidence")

  r2   <- summary(fit)$r.squared
  pval <- summary(fit)$coefficients[2, 4]
  plab <- if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)

  plot(xf, yf,
       xlim = plot_xlim, ylim = plot_ylim,
       xaxs = "i", yaxs = "i",
       col = cf, pch = 16, cex = 0.9,
       xlab = xlab, ylab = ylab, main = main,
       bty = "l", las = 1,
       cex.main = 0.80, cex.lab = 0.72, cex.axis = 0.65)

  polygon(c(xseq, rev(xseq)),
          c(ci[, "lwr"], rev(ci[, "upr"])),
          col = adjustcolor("grey40", alpha.f = 0.15), border = NA)
  abline(fit, col = "grey30", lwd = 1.5)

  legend("topright",
         legend = c(sprintf("R²=%.3f", r2), plab),
         bty = "n", cex = 0.58)
  invisible(NULL)
}

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash or elm")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "15", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  stake_raw <- stake_all %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  cat("Samples (", sub_info$name, "):", nrow(stake_raw), "\n")

  N_ROWS      <- length(Y_VARS)
  N_DATA_COLS <- length(BA_VARS)
  N_COLS      <- N_DATA_COLS + 1

  layout_mat <- matrix(0, nrow = N_ROWS, ncol = N_COLS)
  panel_idx  <- 1L
  for (r in seq_along(Y_VARS)) {
    for (c in seq_along(BA_VARS)) {
      layout_mat[r, c] <- panel_idx
      panel_idx <- panel_idx + 1L
    }
  }
  legend_idx <- panel_idx
  layout_mat[1, N_COLS] <- legend_idx

  open_png(file.path(out_dir, "15_tree_ba_scatter.png"),
           width_px  = 300 * N_COLS,
           height_px = 300 * N_ROWS + 80,
           res       = plot_resolution)
  minimal_par(mar = c(4.2, 4, 2.5, 0.5))
  layout(layout_mat, widths = c(rep(1, N_DATA_COLS), 0.65))

  for (r in seq_along(Y_VARS)) {
    yvar <- Y_VARS[r]
    for (c in seq_along(BA_VARS)) {
      bavar    <- BA_VARS[c]
      tree_lbl <- tools::toTitleCase(sub("_ba$", "", bavar))
      draw_ba_scatter(
        x_vals      = stake_raw[[bavar]],
        y_vals      = stake_raw[[yvar]],
        stand_types = stake_raw$stand_type,
        xlab        = BA_LABELS[bavar],
        ylab        = Y_LABELS[yvar],
        main        = paste0(tree_lbl, " BA – ", Y_LABELS[yvar])
      )
    }
  }

  par(mar = c(1, 1, 1, 1))
  plot.new()
  legend("center",
         legend = stand_order,
         col    = STAND_COLORS[stand_order],
         pch = 16, pt.cex = 1.3,
         bty = "n", cex = 0.85,
         title = "Stand type", title.font = 2)

  dev.off()
  cat("Figure 15 written to", file.path(out_dir, "15_tree_ba_scatter.png"), "\n")
}
