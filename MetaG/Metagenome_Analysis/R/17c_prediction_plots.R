# Figure 17c: M3 prediction plots for all response variables.
# X-axis: AM basal area (am_ba) gradient, extrapolated to 140% of observed range.
# Two lines per plot: pH at 10th vs 90th percentile of the data.
# All other predictors held at their mean.
# Data points overlaid, colored by stand type.
# Outputs one PNG per response variable to figures/17c/with_ash/ and without_ash/.

suppressMessages({
  library(dplyr)
  library(stringr)
  library(glmmTMB)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

# ── Response definitions (same as script 17) ──────────────────────────────────

RESPONSE_DEFS <- list(
  list(name = "Total CAZy",        origin = NULL,                substrate = NULL,            section = "Total"),
  list(name = "Plant Biomass",     origin = "Plant Biomass",     substrate = NULL,            section = "Origin"),
  list(name = "Fungal Biomass",    origin = "Fungal Biomass",    substrate = NULL,            section = "Origin"),
  list(name = "Bacterial Biomass", origin = "Bacterial Biomass", substrate = NULL,            section = "Origin"),
  list(name = "Cellulose",         origin = "Plant Biomass",     substrate = "Cellulose",     section = "Substrate"),
  list(name = "Hemicellulose",     origin = "Plant Biomass",     substrate = "Hemicellulose", section = "Substrate"),
  list(name = "Lignin",            origin = "Plant Biomass",     substrate = "Lignin",        section = "Substrate"),
  list(name = "Chitin",            origin = "Fungal Biomass",    substrate = "Chitin",        section = "Substrate"),
  list(name = "Glucans",           origin = "Fungal Biomass",    substrate = "Glucans",       section = "Substrate"),
  list(name = "Peptidoglycan",     origin = "Bacterial Biomass", substrate = "Peptidoglycan", section = "Substrate")
)

agg_pgc <- function(data, filter_origin = NULL, filter_substrate = NULL) {
  # Total CAZy counts every family, whatever the CAZyme substrate scope in 00_config.R.
  if (is.null(filter_origin) && is.null(filter_substrate)) {
    return(data %>% distinct(sample, stand_type) %>% left_join(read_total_cazy_pgc(), by = "sample"))
  }
  d <- data
  if (!is.null(filter_origin))    d <- d[d$origin    == filter_origin,    ]
  if (!is.null(filter_substrate)) d <- d[d$substrate == filter_substrate, ]
  d <- unique(d[, c("sample", "family", "stand_type", "count", "orthodb_geo_mean")])
  d %>%
    group_by(sample, stand_type) %>%
    summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop")
}

# ── Shared data ───────────────────────────────────────────────────────────────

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

col_lo <- "steelblue3"
col_hi <- "firebrick3"

# ── Main loop ─────────────────────────────────────────────────────────────────

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "17c", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  stake_raw_env <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
    filter(metagenomics == "yes")
  stake_raw_env$am_ba <- stake_raw_env$basal_area_cm2_per_m2_AM
  stake_env <- stake_raw_env %>%
    select(stake, pH, CN_ratio, vwc = `vwc_2026-06-15`,
           its_richness = ITS_OTU_richness, am_ba) %>%
    left_join(its_qpcr,   by = "stake") %>%
    left_join(sap_pct_df, by = "stake")

  for (rd in RESPONSE_DEFS) {
    cat(sprintf("\n── %s / %s ──\n", sub_info$name, rd$name))

    pgc_df <- agg_pgc(cazy_long_v2, rd$origin, rd$substrate)

    d <- pgc_df %>%
      mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
      left_join(stake_env, by = "stake")

    ok <- is.finite(d$pgc) & is.finite(d$pH) & is.finite(d$CN_ratio) &
          is.finite(d$vwc) & is.finite(d$its_copies) &
          is.finite(d$its_richness) & is.finite(d$sap_pct) &
          is.finite(d$am_ba)
    d  <- d[ok, ]
    if (nrow(d) < 10) { cat("Skipped (n<10)\n"); next }
    d$stand_type <- factor(d$stand_type, levels = stand_order)

    # Scale ITS predictors (same as script 17)
    d$its_copies   <- d$its_copies   / sd(d$its_copies)
    d$its_richness <- d$its_richness / sd(d$its_richness)
    d$sap_pct      <- d$sap_pct      / sd(d$sap_pct)

    # Diagnostics and model choice (same logic as script 17)
    zero_pct    <- mean(d$pgc == 0)
    sw_p        <- tryCatch(shapiro.test(residuals(lm(pgc ~ pH + CN_ratio + vwc, data = d)))$p.value,
                            error = function(e) 1)
    use_tweedie <- zero_pct > 0.15 || sw_p < 0.05

    if (use_tweedie) {
      m3 <- tryCatch(suppressWarnings(
        glmmTMB(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness + sap_pct + am_ba,
                family = tweedie(link = "log"), data = d)
      ), error = function(e) NULL)
      if (is.null(m3) || !is.finite(AIC(m3))) { use_tweedie <- FALSE; m3 <- NULL }
    }
    if (!use_tweedie) {
      m3 <- lm(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness + sap_pct + am_ba, data = d)
    }
    cat(sprintf("  n=%d  family=%s  AIC=%.1f\n",
                nrow(d), if (use_tweedie) "Tw-GLM" else "Gaussian", AIC(m3)))

    # Prediction helpers
    x_data_lo   <- min(d$am_ba)
    x_data_hi   <- max(d$am_ba)
    x_seq       <- seq(0, x_data_hi * 1.4, length.out = 400)
    ph_lo       <- quantile(d$pH, 0.10)
    ph_hi       <- quantile(d$pH, 0.90)
    mean_CN     <- mean(d$CN_ratio)
    mean_vwc    <- mean(d$vwc)
    mean_its_cop  <- mean(d$its_copies)
    mean_its_rich <- mean(d$its_richness)
    mean_sap      <- mean(d$sap_pct)

    pred_row <- function(x_val, ph_val) {
      data.frame(pH = ph_val, CN_ratio = mean_CN, vwc = mean_vwc,
                 its_copies = mean_its_cop, its_richness = mean_its_rich,
                 sap_pct = mean_sap, am_ba = x_val)
    }

    get_ci <- function(df) {
      if (inherits(m3, "glmmTMB")) {
        p <- predict(m3, newdata = df, type = "link", se.fit = TRUE)
        data.frame(x   = df$am_ba,
                   fit = exp(p$fit),
                   lo  = exp(p$fit - 1.96 * p$se.fit),
                   hi  = exp(p$fit + 1.96 * p$se.fit))
      } else {
        p <- predict(m3, newdata = df, se.fit = TRUE)
        data.frame(x   = df$am_ba,
                   fit = p$fit,
                   lo  = p$fit - 1.96 * p$se.fit,
                   hi  = p$fit + 1.96 * p$se.fit)
      }
    }

    grid_lo <- do.call(rbind, lapply(x_seq, pred_row, ph_val = ph_lo))
    grid_hi <- do.call(rbind, lapply(x_seq, pred_row, ph_val = ph_hi))
    pred_lo <- get_ci(grid_lo)
    pred_hi <- get_ci(grid_hi)

    in_range <- pred_lo$x >= x_data_lo & pred_lo$x <= x_data_hi

    ylim <- c(0, max(c(d$pgc, pred_lo$hi[in_range], pred_hi$hi[in_range]),
                     na.rm = TRUE) * 1.08)

    # Figure
    fname <- gsub("[/ ]", "_", tolower(rd$name))
    open_png(file.path(out_dir, sprintf("17c_%s.png", fname)),
             width_px = 900, height_px = 750, res = plot_resolution)
    minimal_par(mar = c(4.5, 4.8, 3, 1.5))

    plot(NA,
         xlim = c(0, x_data_hi * 1.4), ylim = ylim,
         xlab = expression("AM Basal Area (m"^2 ~ "m"^-2 ~ ")"),
         ylab = sprintf("%s (pseudo-genome counts)", rd$name),
         main = rd$name,
         cex.main = 0.95, cex.lab = 0.85, cex.axis = 0.8)

    # ── Ribbons: extrapolation zone first (muted), then overdraw in-range ──
    for (pred in list(pred_lo, pred_hi)) {
      col_base <- if (identical(pred, pred_lo)) col_lo else col_hi
      polygon(c(pred$x, rev(pred$x)),
              c(pred$lo, rev(pred$hi)),
              col = adjustcolor(col_base, 0.07), border = NA)
    }
    for (pred in list(pred_lo, pred_hi)) {
      col_base <- if (identical(pred, pred_lo)) col_lo else col_hi
      ir <- in_range
      polygon(c(pred$x[ir], rev(pred$x[ir])),
              c(pred$lo[ir], rev(pred$hi[ir])),
              col = adjustcolor(col_base, 0.18), border = NA)
    }

    # ── Lines: muted full range, then overdraw in-range with full color ──
    lines(pred_lo$x, pred_lo$fit, col = adjustcolor(col_lo, 0.35), lwd = 2.2, lty = 2)
    lines(pred_hi$x, pred_hi$fit, col = adjustcolor(col_hi, 0.35), lwd = 2.2, lty = 1)
    lines(pred_lo$x[in_range], pred_lo$fit[in_range], col = col_lo, lwd = 2.2, lty = 2)
    lines(pred_hi$x[in_range], pred_hi$fit[in_range], col = col_hi, lwd = 2.2, lty = 1)

    # ── Data range boundary lines ──
    abline(v = x_data_lo, lty = 3, col = "grey55", lwd = 0.9)
    abline(v = x_data_hi, lty = 3, col = "grey55", lwd = 0.9)

    # ── Data points ──
    points(d$am_ba, d$pgc,
           pch = 16,
           col = adjustcolor(STAND_COLORS[as.character(d$stand_type)], 0.8),
           cex = 0.9)

    legend("topright",
           legend = c(sprintf("Low pH (10th pctile, %.2f)",  ph_lo),
                      sprintf("High pH (90th pctile, %.2f)", ph_hi),
                      as.character(stand_order)),
           col    = c(col_lo, col_hi, STAND_COLORS[stand_order]),
           lty    = c(2, 1, rep(NA, length(stand_order))),
           pch    = c(NA, NA, rep(16, length(stand_order))),
           lwd    = c(2.2, 2.2, rep(NA, length(stand_order))),
           pt.cex = c(NA, NA, rep(1.1, length(stand_order))),
           bty    = "n", cex = 0.72)

    mtext(sprintf("At mean CN=%.2f, VWC=%.2f, ITS covariates at mean  |  dotted lines = data range",
                  mean(d$CN_ratio), mean(d$vwc, na.rm = TRUE)),
          side = 1, line = 3.5, cex = 0.62, col = "gray50")

    dev.off()
    cat("  Saved:", sprintf("17c_%s.png", fname), "\n")
  }
}
