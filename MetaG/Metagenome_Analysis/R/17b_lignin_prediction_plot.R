# Figure 17b: Prediction plots for the lignin CAZyme M3 model.
# Option C: single panel (pH gradient × VWC percentiles, pine reference) with
#           data points colored by stand type + right marginal strip of stand EMMs.
# Option A: faceted by stand type, same pH × VWC prediction in each panel.
# Both options output for with_ash and without_ash subsets.

suppressMessages({
  library(dplyr)
  library(stringr)
  library(glmmTMB)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

# ── Shared data (mirrors script 17) ───────────────────────────────────────────

all_cazy_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)

its_clean  <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
sap_pct_df <- its_clean %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = TRUE),
    sap_reads   = sum(read_count[grepl("saprotroph", primary_lifestyle,
                                        ignore.case = TRUE)], na.rm = TRUE),
    sap_pct     = sap_reads / total_reads,
    .groups     = "drop"
  ) %>%
  select(stake, sap_pct)

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "17b", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ── Assemble lignin dataset ────────────────────────────────────────────────

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  pgc_df <- cazy_long_v2 %>%
    filter(origin == "Plant Biomass", substrate == "Lignin") %>%
    distinct(sample, family, stand_type, count, orthodb_geo_mean) %>%
    group_by(sample, stand_type) %>%
    summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop")

  stake_env <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
    filter(metagenomics == "yes") %>%
    select(stake, pH, CN_ratio, vwc = `vwc_2026-06-15`,
           its_richness = ITS_OTU_richness) %>%
    left_join(its_qpcr,   by = "stake") %>%
    left_join(sap_pct_df, by = "stake")

  d <- pgc_df %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(stake_env, by = "stake")

  ok <- is.finite(d$pgc) & is.finite(d$pH) & is.finite(d$CN_ratio) &
        is.finite(d$vwc) & is.finite(d$its_copies) &
        is.finite(d$its_richness) & is.finite(d$sap_pct)
  d  <- d[ok, ]

  # A stand can lose every sample to missing predictors (e.g. ash has no sap_pct);
  # keep only fitted levels, since predict() fails on levels the model never saw.
  dropped_stands <- setdiff(stand_order, as.character(d$stand_type))
  if (length(dropped_stands) > 0) {
    cat(sprintf("%s: no complete samples for %s; dropped from model and plots\n",
                sub_info$name, paste(dropped_stands, collapse = ", ")))
  }
  stand_order  <- setdiff(stand_order, dropped_stands)
  d$stand_type <- factor(d$stand_type, levels = stand_order)

  # Scale ITS predictors (same as fit_models in script 17)
  d$its_copies   <- d$its_copies   / sd(d$its_copies)
  d$its_richness <- d$its_richness / sd(d$its_richness)
  d$sap_pct      <- d$sap_pct      / sd(d$sap_pct)

  cat(sprintf("\n%s: n=%d, pH [%.2f–%.2f], VWC [%.2f–%.2f]\n",
              sub_info$name, nrow(d), min(d$pH), max(d$pH),
              min(d$vwc, na.rm=TRUE), max(d$vwc, na.rm=TRUE)))

  # ── Fit M3 ────────────────────────────────────────────────────────────────

  m3 <- suppressWarnings(
    glmmTMB(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness +
              sap_pct + stand_type,
            family = tweedie(link = "log"), data = d)
  )
  cat("M3 AIC:", round(AIC(m3), 1), "\n")
  print(round(summary(m3)$coefficients$cond[, c(1,4)], 4))

  # ── Prediction helpers ─────────────────────────────────────────────────────

  ph_seq   <- seq(min(d$pH), max(d$pH), length.out = 120)
  vwc_lo   <- quantile(d$vwc, 0.10, na.rm = TRUE)
  vwc_hi   <- quantile(d$vwc, 0.90, na.rm = TRUE)

  mean_CN       <- mean(d$CN_ratio,     na.rm = TRUE)
  mean_its_cop  <- mean(d$its_copies,   na.rm = TRUE)
  mean_its_rich <- mean(d$its_richness, na.rm = TRUE)
  mean_sap      <- mean(d$sap_pct,      na.rm = TRUE)
  mean_ph       <- mean(d$pH,           na.rm = TRUE)
  mean_vwc      <- mean(d$vwc,          na.rm = TRUE)

  pred_row <- function(ph = mean_ph, vwc = mean_vwc, stand = stand_order[1]) {
    data.frame(pH = ph, CN_ratio = mean_CN, vwc = vwc,
               its_copies = mean_its_cop, its_richness = mean_its_rich,
               sap_pct = mean_sap,
               stand_type = factor(stand, levels = stand_order))
  }

  get_ci <- function(df) {
    p   <- predict(m3, newdata = df, type = "link", se.fit = TRUE)
    data.frame(pH = df$pH, stand = as.character(df$stand_type),
               fit = exp(p$fit),
               lo  = exp(p$fit - 1.96 * p$se.fit),
               hi  = exp(p$fit + 1.96 * p$se.fit))
  }

  # pH gradient predictions at low / high VWC (reference stand = pine)
  ref_stand   <- stand_order[1]
  grid_lo     <- do.call(rbind, lapply(ph_seq, pred_row, vwc = vwc_lo, stand = ref_stand))
  grid_hi     <- do.call(rbind, lapply(ph_seq, pred_row, vwc = vwc_hi, stand = ref_stand))
  pred_lo     <- get_ci(grid_lo)
  pred_hi     <- get_ci(grid_hi)

  # Marginal means per stand type (at mean pH, mean VWC)
  emm_df <- do.call(rbind, lapply(stand_order, function(st) {
    get_ci(pred_row(ph = mean_ph, vwc = mean_vwc, stand = st))
  }))

  # Shared y limits
  ylim <- c(0, max(c(d$pgc, pred_lo$hi, pred_hi$hi, emm_df$hi),
                   na.rm = TRUE) * 1.08)

  col_lo <- "steelblue3"
  col_hi <- "firebrick3"

  # ── Option C: single panel + marginal strip ────────────────────────────────

  open_png(file.path(out_dir, "17b_lignin_C.png"),
           width_px = 1100, height_px = 700, res = plot_resolution)

  layout(matrix(c(1, 2), nrow = 1), widths = c(3.8, 1))

  # Main panel
  par(mar = c(4.5, 4.5, 3, 0.8), bty = "l", las = 1,
      mgp = c(2.4, 0.6, 0), tcl = -0.3)

  plot(NA,
       xlim = range(d$pH), ylim = ylim,
       xlab = "pH", ylab = "Lignin CAZymes (pseudo-genome counts)",
       #main = sprintf("Lignin — %s", sub_info$name),
       cex.main = 0.9, cex.lab = 0.85, cex.axis = 0.8, axes=FALSE)

  # CI ribbons
  polygon(c(pred_lo$pH, rev(pred_lo$pH)), c(pred_lo$lo, rev(pred_lo$hi)),
          col = adjustcolor(col_lo, 0.18), border = NA)
  polygon(c(pred_hi$pH, rev(pred_hi$pH)), c(pred_hi$lo, rev(pred_hi$hi)),
          col = adjustcolor(col_hi, 0.18), border = NA)

  lines(pred_lo$pH, pred_lo$fit, col = col_lo, lwd = 2.2, lty = 2)
  lines(pred_hi$pH, pred_hi$fit, col = col_hi, lwd = 2.2, lty = 1)

  axis(1, cex.axis=0.8)
  axis(2, cex.axis=0.8)
  #box(bty="o")

  # Raw data colored by stand type
  points(d$pH, d$pgc,
         pch = 16,
         col = adjustcolor(STAND_COLORS[as.character(d$stand_type)], 0.8),
         cex = 0.9)

  legend("topright",
         legend = c(sprintf("Low VWC (10th pctile, %.2f)", vwc_lo),
                    sprintf("High VWC (90th pctile, %.2f)", vwc_hi),
                    stand_order),
         col    = c(col_lo, col_hi, STAND_COLORS[stand_order]),
         lty    = c(2, 1, rep(NA, length(stand_order))),
         pch    = c(NA, NA, rep(16, length(stand_order))),
         lwd    = c(2.2, 2.2, rep(NA, length(stand_order))),
         pt.cex = c(NA, NA, rep(1.1, length(stand_order))),
         bty    = "n", cex = 0.72)

  mtext(sprintf("Predictions at pine ref., and mean CN, ITS, sap%%",
                sub_info$name),
        side = 1, line = 3.2, cex = 0.62, col = "gray50")

  # Right strip: stand marginal means — own y scale
  par(mar = c(4.5, 0.5, 3, 3.5), bty = "n", las = 1,
      mgp = c(2.4, 0.6, 0), tcl = -0.3)

  n_st     <- length(stand_order)
  strip_ylim <- c(min(emm_df$lo) * 0.9, max(emm_df$hi) * 1.1)
  plot(NA,
       xlim = c(0.4, n_st + 0.6), ylim = strip_ylim,
       axes = FALSE, xlab = "", ylab = "")

  axis(4, cex.axis = 0.75)
  axis(1, at = seq_len(n_st), labels = stand_order,
       cex.axis = 0.65, tick = FALSE, line = -0.5)
  mtext("Stand type EMM\n(mean pH & VWC)",
        side = 3, cex = 0.6, line = 0.4, col = "gray30")
  #abline(h = pretty(strip_ylim, n = 4), col = "gray88", lwd = 0.7)

  for (i in seq_len(n_st)) {
    col_i <- STAND_COLORS[emm_df$stand[i]]
    segments(i, emm_df$lo[i], i, emm_df$hi[i],
             col = adjustcolor(col_i, 0.6), lwd = 2)
    points(i, emm_df$fit[i],
           pch = 21, bg = col_i, col = "white", cex = 1.6, lwd = 1.5)
  }

  dev.off()
  cat("Option C saved:", file.path(out_dir, "17b_lignin_C.png"), "\n")

  # ── Option A: faceted by stand type ───────────────────────────────────────

  n_st <- length(stand_order)
  open_png(file.path(out_dir, "17b_lignin_A.png"),
           width_px = 260 * n_st + 80, height_px = 700, res = plot_resolution)

  layout(matrix(seq_len(n_st), nrow = 1))
  par(oma = c(0, 3.8, 0, 0))

  for (s_i in seq_along(stand_order)) {
    st    <- stand_order[s_i]
    is_first <- s_i == 1
    is_last <- s_i == length(stand_order)

    par(mar = c(4.5, 0.8, 3, 0.5),
        bty = "l", las = 1, mgp = c(2.4, 0.6, 0), tcl = -0.3)

    grid_lo_st <- do.call(rbind, lapply(ph_seq, pred_row,
                                         vwc = vwc_lo, stand = st))
    grid_hi_st <- do.call(rbind, lapply(ph_seq, pred_row,
                                         vwc = vwc_hi, stand = st))
    p_lo_st <- get_ci(grid_lo_st)
    p_hi_st <- get_ci(grid_hi_st)
    d_st    <- d[as.character(d$stand_type) == st, ]

    plot(NA,
         xlim = range(d$pH), ylim = ylim,
         xlab = "pH", ylab = "",
         main = st, col.main = STAND_COLORS[st],
         cex.main = 1.0, cex.lab = 0.85, cex.axis = 0.8,
         axes=FALSE)

    polygon(c(p_lo_st$pH, rev(p_lo_st$pH)), c(p_lo_st$lo, rev(p_lo_st$hi)),
            col = adjustcolor(col_lo, 0.18), border = NA)
    polygon(c(p_hi_st$pH, rev(p_hi_st$pH)), c(p_hi_st$lo, rev(p_hi_st$hi)),
            col = adjustcolor(col_hi, 0.18), border = NA)

    lines(p_lo_st$pH, p_lo_st$fit, col = col_lo, lwd = 2.2, lty = 2)
    lines(p_hi_st$pH, p_hi_st$fit, col = col_hi, lwd = 2.2, lty = 1)

    if (is_first) {
      axis(2, cex.axis=0.8, labels=TRUE)
    } else {
      axis(2, cex.axis=0.8, labels=FALSE)
    }

    axis(1, cex.axis=0.8)

    box(bty="o")

    points(d_st$pH, d_st$pgc,
           pch = 16,
           col = adjustcolor(STAND_COLORS[st], 0.85),
           cex = 1.0)

    if (is_last) {
      legend("topright",
             legend = c(sprintf("Low VWC (10th, %.2f)", vwc_lo),
                        sprintf("High VWC (90th, %.2f)", vwc_hi)),
             col = c(col_lo, col_hi), lty = c(2, 1), lwd = 2.2,
             bty = "n", cex = 0.75)
    }
  }

  op <- par(las = 0)
  mtext("Lignin CAZymes (pseudo-genome counts)", side = 2, outer = TRUE,
        line = 2.6, cex = 0.8)
  par(op)

  dev.off()
  cat("Option A saved:", file.path(out_dir, "17b_lignin_A.png"), "\n")
}
