# Figure 16: Interaction plots — pH and C:N vs. CAZy aggregate pseudo-genome counts,
# with separate OLS regression lines + 95% CI ribbons per stand type.
# Layout: 4 rows (Total, Plant, Fungal, Bacterial) x 2 cols (pH, C:N) + legend.
# Outputs to figures/16/with_ash/ and figures/16/without_ash/

suppressMessages({
  library(dplyr)
  library(stringr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

all_cazy_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

ORIGINS <- c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass")

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash or elm")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "16", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  origin_pgc <- cazy_long_v2 %>%
    filter(origin %in% ORIGINS) %>%
    distinct(sample, family, stand_type, origin, count, orthodb_geo_mean) %>%
    group_by(sample, stand_type, origin) %>%
    summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop")

  total_pgc <- cazy_long_v2 %>%
    filter(origin %in% ORIGINS) %>%
    distinct(sample, family, stand_type, count, orthodb_geo_mean) %>%
    group_by(sample, stand_type) %>%
    summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop") %>%
    mutate(origin = "Total CAZy")

  all_pgc <- bind_rows(
    total_pgc,
    origin_pgc
  ) %>%
    mutate(origin = factor(origin, levels = c("Total CAZy", ORIGINS)))

  stake_env <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
    filter(metagenomics == "yes") %>%
    select(stake, pH, CN_ratio)

  all_pgc <- all_pgc %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(stake_env, by = "stake")

  draw_interaction_panel <- function(x_vals, y_vals, stand_types,
                                      xlab = "", ylab = "", main = "") {
    ok <- is.finite(x_vals) & is.finite(y_vals)
    xf <- x_vals[ok]
    yf <- y_vals[ok]
    sf <- factor(as.character(stand_types[ok]), levels = stand_order)

    if (sum(ok) < 6) { plot.new(); return(invisible(NULL)) }

    xlim <- range(xf); xpad <- diff(xlim) * 0.08 + 0.01
    ylim <- range(yf); ypad <- diff(ylim) * 0.18 + 1e-9
    plot_xlim <- xlim + c(-xpad, xpad)
    plot_ylim <- c(ylim[1] - ypad * 0.3, ylim[2] + ypad)

    int_pval <- tryCatch({
      m_add <- lm(yf ~ xf + sf)
      m_int <- lm(yf ~ xf * sf)
      anova(m_add, m_int)[["Pr(>F)"]][2]
    }, error = function(e) NA_real_)
    int_lab <- if (is.na(int_pval)) "p_int = NA" else
      if (int_pval < 0.001) "p_int < 0.001" else sprintf("p_int = %.3f", int_pval)

    plot(xf, yf,
         xlim = plot_xlim, ylim = plot_ylim,
         xaxs = "i", yaxs = "i",
         col  = STAND_COLORS[as.character(sf)], pch = 16, cex = 0.8,
         xlab = xlab, ylab = ylab, main = main,
         bty  = "l", las = 1,
         cex.main = 0.82, cex.lab = 0.72, cex.axis = 0.65)

    for (st in stand_order) {
      idx <- sf == st & is.finite(xf) & is.finite(yf)
      if (sum(idx) < 3) next
      x_sub <- xf[idx]; y_sub <- yf[idx]
      fit_st <- lm(y_sub ~ x_sub)
      xseq   <- seq(min(x_sub), max(x_sub), length.out = 200)
      ci_st  <- predict(fit_st, newdata = data.frame(x_sub = xseq), interval = "confidence")
      col_st <- STAND_COLORS[st]
      polygon(c(xseq, rev(xseq)),
              c(ci_st[, "lwr"], rev(ci_st[, "upr"])),
              col = adjustcolor(col_st, alpha.f = 0.12), border = NA)
      lines(xseq, ci_st[, "fit"], col = col_st, lwd = 1.8)
    }

    is_sig <- !is.na(int_pval) && int_pval < 0.05
    legend("topright",
           legend = int_lab,
           bty    = "n",
           cex    = 0.58,
           text.col = if (is_sig) "firebrick3" else "gray30",
           text.font = if (is_sig) 2L else 1L)

    invisible(NULL)
  }

  PANEL_ORIGINS <- levels(all_pgc$origin)
  PRED_VARS     <- c("pH", "CN_ratio")
  PRED_LABELS   <- c("pH" = "Soil pH", "CN_ratio" = "C:N ratio")

  N_ROWS      <- length(PANEL_ORIGINS)
  N_DATA_COLS <- length(PRED_VARS)
  N_COLS      <- N_DATA_COLS + 1

  layout_mat <- matrix(0, nrow = N_ROWS, ncol = N_COLS)
  panel_idx  <- 1L
  for (r in seq_len(N_ROWS)) {
    for (c in seq_len(N_DATA_COLS)) {
      layout_mat[r, c] <- panel_idx
      panel_idx <- panel_idx + 1L
    }
  }
  legend_idx <- panel_idx
  layout_mat[1, N_COLS] <- legend_idx

  open_png(file.path(out_dir, "16_interaction_plots.png"),
           width_px  = 320 * N_COLS,
           height_px = 290 * N_ROWS + 80,
           res       = plot_resolution)
  minimal_par(mar = c(4.2, 4.2, 2.5, 0.5))
  layout(layout_mat, widths = c(rep(1, N_DATA_COLS), 0.55))

  for (o in PANEL_ORIGINS) {
    d <- filter(all_pgc, origin == o)
    short_lbl <- sub(" Biomass", "", o)
    for (pvar in PRED_VARS) {
      draw_interaction_panel(
        x_vals      = d[[pvar]],
        y_vals      = d$pgc,
        stand_types = d$stand_type,
        xlab        = PRED_LABELS[pvar],
        ylab        = "Pseudo-genome counts",
        main        = paste0(short_lbl, " – ", sub("CN_ratio", "C:N", pvar))
      )
    }
  }

  par(mar = c(1, 1, 1, 1))
  plot.new()
  legend("center",
         legend = stand_order,
         col    = STAND_COLORS[stand_order],
         pch    = 16, lty = 1, lwd = 1.8, pt.cex = 1.1,
         bty    = "n", cex = 0.85,
         title = "Stand type", title.font = 2)

  dev.off()
  cat("Figure 16 written to", file.path(out_dir, "16_interaction_plots.png"), "\n")
}
