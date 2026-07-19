#!/usr/bin/env Rscript
# scatter_fb_ratio_am.R
# Scatter plots of fungal:bacterial CAZyme log-ratio vs AM tree predictors.
# Responses: overall F:B ratio, ratio by origin (4 categories), ratio by
# substrate (12 categories).  Points coloured by stand type; OLS fit + 95% CI.
#
# Ratio files from: CAZy_readMapping_data/data/cazy_ratios/
# Output:           figures/scatter_fb_ratio/

suppressMessages(library(readr))
suppressMessages(library(dplyr))
suppressMessages(library(stringr))

source("R/00_config.R")

PROJECT_DIR <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun"
RATIO_DIR   <- file.path(PROJECT_DIR,
                "MetaG/CAZy_readMapping_data/data/cazy_ratios")
STAKE_CSV   <- file.path(PROJECT_DIR, "data/stake_data.csv")
OUT_DIR     <- file.path(FIG_DIR, "scatter_fb_ratio")

# ── Load stake covariates ─────────────────────────────────────────────────────
stake_data <- read_csv(STAKE_CSV, show_col_types = FALSE)

# ── Helper: attach stake ID + AM covariates to a ratio data frame ─────────────
attach_covariates <- function(df) {
  df |>
    mutate(
      stake      = str_extract(sample, "(?<=GEO-)\\d+-\\d+"),
      stand_type = if_else(stand_type == "ash or elm", "ash", stand_type)
    ) |>
    left_join(
      stake_data |> select(stake,
                           am_ba    = AM_percent_basal_area,
                           am_stems = stems_per_m2_AM),
      by = "stake"
    )
}

# ── Load all ratio files ───────────────────────────────────────────────────────
overall   <- attach_covariates(read_tsv(file.path(RATIO_DIR, "ratio_overall.tsv"),
                                        show_col_types = FALSE))
by_origin <- attach_covariates(read_tsv(file.path(RATIO_DIR, "ratio_by_origin.tsv"),
                                        show_col_types = FALSE))
by_sub    <- attach_covariates(read_tsv(file.path(RATIO_DIR, "ratio_by_substrate.tsv"),
                                        show_col_types = FALSE))

cat("Overall:      ", nrow(overall),   "rows,",
    length(unique(overall$sample)),     "samples\n")
cat("By origin:    ", nrow(by_origin), "rows,",
    length(unique(by_origin$origin)),   "origins\n")
cat("By substrate: ", nrow(by_sub),    "rows,",
    length(unique(by_sub$substrate)),   "substrates\n")

# ── AM predictors ─────────────────────────────────────────────────────────────
am_preds <- list(
  list(var = "am_ba",    lab = "AM Basal Area (% of total)"),
  list(var = "am_stems", lab = "AM Stem Density (stems per m²)")
)

# ── Core scatter-plot function ────────────────────────────────────────────────
# Draws one panel onto the current graphics device.
draw_scatter <- function(x_var, y_var, xlab, ylab, data, colors,
                         global_ylim = NULL, yaxt = "s", is_leftmost = TRUE,
                         title = NULL) {
  x   <- data[[x_var]]
  y   <- data[[y_var]]
  col <- colors[data$stand_type]

  ok  <- is.finite(x) & is.finite(y)
  xf  <- x[ok]; yf <- y[ok]; cf <- col[ok]

  if (sum(ok) < 4) {
    par(mar = c(4.5, if (is_leftmost) 4.5 else 0.8, 2.5, 0.8))
    plot.new()
    if (!is.null(title)) mtext(title, side = 3, line = 0.5, cex = 0.75, font = 2)
    return(invisible(FALSE))
  }

  xlim      <- range(xf); xpad <- diff(xlim) * 0.08
  plot_xlim <- xlim + c(-xpad, xpad)
  ylim_use  <- if (!is.null(global_ylim)) global_ylim else {
    yl <- range(yf); yp <- diff(yl) * 0.08; yl + c(-yp, yp)
  }

  fit  <- lm(yf ~ xf)
  xseq <- seq(plot_xlim[1], plot_xlim[2], length.out = 300)
  ci   <- predict(fit, newdata = data.frame(xf = xseq), interval = "confidence")

  r2   <- summary(fit)$r.squared
  pval <- summary(fit)$coefficients[2, 4]
  plab <- if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)

  sig      <- pval < 0.05
  line_col <- if (sig) "grey10" else "grey60"
  ci_alpha <- if (sig) 0.30    else 0.10

  par(mar = c(4.5, if (is_leftmost) 4.5 else 0.8, 2.5, 0.8))
  plot(xf, yf,
       xlim = plot_xlim, ylim = ylim_use,
       xaxs = "i", yaxs = "i",
       col  = cf, pch = 16, cex = 0.95,
       xlab = xlab,
       ylab = if (is_leftmost) ylab else "",
       yaxt = yaxt,
       bty  = "l", las = 1,
       cex.axis = 0.75, cex.lab = 0.85)

  polygon(c(xseq, rev(xseq)),
          c(ci[, "lwr"], rev(ci[, "upr"])),
          col = adjustcolor("grey40", alpha.f = ci_alpha), border = NA)
  abline(fit, col = line_col, lwd = 1.5)

  legend("topright",
         legend = c(sprintf("R² = %.3f", r2), plab),
         bty = "n", cex = 0.70)

  if (!is.null(title))
    mtext(title, side = 3, line = 0.5, cex = 0.78, font = 2, adj = 0.5)

  invisible(TRUE)
}

# ── Stand-type legend (blank panel) ───────────────────────────────────────────
draw_legend <- function(data, colors) {
  par(mar = c(1, 0.5, 1, 0.5))
  plot.new()
  present <- STAND_ORDER[STAND_ORDER %in% unique(data$stand_type)]
  legend("center",
         legend = present, fill = colors[present],
         border = NA, bty = "n", cex = 0.90,
         title = "Stand type", title.font = 2)
}

# ── Figure 1: Overall F:B ratio ───────────────────────────────────────────────
write_overall_fig <- function(data, sub_name, sub_dir) {
  yv    <- "log_ratio"
  ylab  <- "log(F:B CAZyme ratio)"
  yl    <- range(data[[yv]][is.finite(data[[yv]])]);
  ypad  <- diff(yl) * 0.10
  gylim <- yl + c(-ypad, ypad)

  n_pred <- length(am_preds)
  # layout: n_pred scatter panels + 1 legend
  mat <- matrix(seq_len(n_pred + 1), nrow = 1)

  out_pdf <- file.path(sub_dir, "overall_fb_ratio_scatter.pdf")
  pdf(out_pdf, width = 3.5 * (n_pred + 1), height = 4.5)
  layout(mat, widths = c(rep(1.4, n_pred), 0.7))

  for (i in seq_along(am_preds)) {
    pred <- am_preds[[i]]
    draw_scatter(pred$var, yv, pred$lab, ylab, data, STAND_COLORS,
                 global_ylim = gylim,
                 yaxt        = if (i == 1) "s" else "n",
                 is_leftmost = (i == 1))
  }
  draw_legend(data, STAND_COLORS)
  dev.off()
  message("  Wrote: ", basename(out_pdf))
}

# ── Figure 2: F:B ratio by origin ────────────────────────────────────────────
write_origin_fig <- function(data, sub_name, sub_dir) {
  origins <- sort(unique(data$origin))
  n_orig  <- length(origins)
  n_pred  <- length(am_preds)
  yv      <- "log_ratio"
  ylab    <- "log(F:B CAZyme ratio)"
  yl      <- range(data[[yv]][is.finite(data[[yv]])]);
  ypad    <- diff(yl) * 0.10
  gylim   <- yl + c(-ypad, ypad)

  # layout: n_orig rows × (n_pred cols + 1 legend col on last row)
  # Build matrix: n_orig rows × (n_pred + 1) cols; legend goes bottom-right
  n_cols <- n_pred + 1
  mat    <- matrix(0L, nrow = n_orig, ncol = n_cols)
  panel  <- 1L
  for (r in seq_len(n_orig)) {
    for (c in seq_len(n_pred)) {
      mat[r, c] <- panel
      panel     <- panel + 1L
    }
  }
  # legend panel: bottom-right cell
  mat[n_orig, n_cols] <- panel

  out_pdf <- file.path(sub_dir, "origin_fb_ratio_scatter.pdf")
  pdf(out_pdf, width = 3.5 * n_cols, height = 4 * n_orig)
  layout(mat, widths = c(rep(1.4, n_pred), 0.7))

  for (orig in origins) {
    sub <- data[data$origin == orig, ]
    for (i in seq_along(am_preds)) {
      pred <- am_preds[[i]]
      draw_scatter(pred$var, yv, pred$lab, ylab, sub, STAND_COLORS,
                   global_ylim = gylim,
                   yaxt        = if (i == 1) "s" else "n",
                   is_leftmost = (i == 1),
                   title       = if (i == 1) orig else NULL)
    }
  }
  draw_legend(data, STAND_COLORS)
  dev.off()
  message("  Wrote: ", basename(out_pdf))
}

# ── Figure 3: F:B ratio by substrate ─────────────────────────────────────────
write_substrate_fig <- function(data, sub_name, sub_dir) {
  substrates <- sort(unique(data$substrate))
  n_sub      <- length(substrates)
  n_pred     <- length(am_preds)
  yv         <- "log_ratio"
  ylab       <- "log(F:B CAZyme ratio)"
  yl         <- range(data[[yv]][is.finite(data[[yv]])]);
  ypad       <- diff(yl) * 0.10
  gylim      <- yl + c(-ypad, ypad)

  n_cols <- n_pred + 1
  mat    <- matrix(0L, nrow = n_sub, ncol = n_cols)
  panel  <- 1L
  for (r in seq_len(n_sub)) {
    for (c in seq_len(n_pred)) {
      mat[r, c] <- panel
      panel     <- panel + 1L
    }
  }
  mat[n_sub, n_cols] <- panel

  out_pdf <- file.path(sub_dir, "substrate_fb_ratio_scatter.pdf")
  pdf(out_pdf, width = 3.5 * n_cols, height = 4 * n_sub)
  layout(mat, widths = c(rep(1.4, n_pred), 0.7))

  for (sub_nm in substrates) {
    sub <- data[data$substrate == sub_nm, ]
    for (i in seq_along(am_preds)) {
      pred <- am_preds[[i]]
      draw_scatter(pred$var, yv, pred$lab, ylab, sub, STAND_COLORS,
                   global_ylim = gylim,
                   yaxt        = if (i == 1) "s" else "n",
                   is_leftmost = (i == 1),
                   title       = if (i == 1) sub_nm else NULL)
    }
  }
  draw_legend(data, STAND_COLORS)
  dev.off()
  message("  Wrote: ", basename(out_pdf))
}

# ── Summary stats table ────────────────────────────────────────────────────────
lm_stats <- function(x_var, y_var, data) {
  x <- data[[x_var]]; y <- data[[y_var]]
  ok <- is.finite(x) & is.finite(y); n <- sum(ok)
  if (n < 4) return(list(r2 = NA_real_, pval = NA_real_, n = n))
  fit  <- lm(y[ok] ~ x[ok])
  list(r2   = summary(fit)$r.squared,
       pval = summary(fit)$coefficients[2, 4],
       n    = n)
}

write_summary_table <- function(overall_d, origin_d, sub_d, sub_dir) {
  rows <- list()

  # Overall
  for (pred in am_preds) {
    s <- lm_stats(pred$var, "log_ratio", overall_d)
    rows[[length(rows) + 1]] <- data.frame(
      Group = "Overall", Category = "—",
      Predictor = pred$lab, R2 = round(s$r2, 3),
      p = round(s$pval, 4), n = s$n, stringsAsFactors = FALSE)
  }

  # By origin
  for (orig in sort(unique(origin_d$origin))) {
    sub <- origin_d[origin_d$origin == orig, ]
    for (pred in am_preds) {
      s <- lm_stats(pred$var, "log_ratio", sub)
      rows[[length(rows) + 1]] <- data.frame(
        Group = "Origin", Category = orig,
        Predictor = pred$lab, R2 = round(s$r2, 3),
        p = round(s$pval, 4), n = s$n, stringsAsFactors = FALSE)
    }
  }

  # By substrate
  for (substrate in sort(unique(sub_d$substrate))) {
    sub <- sub_d[sub_d$substrate == substrate, ]
    for (pred in am_preds) {
      s <- lm_stats(pred$var, "log_ratio", sub)
      rows[[length(rows) + 1]] <- data.frame(
        Group = "Substrate", Category = substrate,
        Predictor = pred$lab, R2 = round(s$r2, 3),
        p = round(s$pval, 4), n = s$n, stringsAsFactors = FALSE)
    }
  }

  tbl <- do.call(rbind, rows)
  tbl$stars <- ifelse(is.na(tbl$p), "",
               ifelse(tbl$p < 0.001, "***",
               ifelse(tbl$p < 0.01,  "**",
               ifelse(tbl$p < 0.05,  "*", ""))))

  write.csv(tbl, file.path(sub_dir, "fb_ratio_am_summary.csv"),
            row.names = FALSE)
  message("  Wrote summary CSV")
}

# ── Subset loop ───────────────────────────────────────────────────────────────
subsets <- list(
  list(name      = "with_ash",
       overall_d = overall,
       origin_d  = by_origin,
       sub_d     = by_sub),
  list(name      = "without_ash",
       overall_d = overall[overall$stand_type != "ash", ],
       origin_d  = by_origin[by_origin$stand_type != "ash", ],
       sub_d     = by_sub[by_sub$stand_type != "ash", ])
)

for (ss in subsets) {
  sub_dir <- file.path(OUT_DIR, ss$name)
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\n── Subset:", ss$name, "(n overall =",
      nrow(ss$overall_d), "samples) ──\n")

  write_overall_fig(ss$overall_d, ss$name, sub_dir)
  write_origin_fig(ss$origin_d,  ss$name, sub_dir)
  write_substrate_fig(ss$sub_d,  ss$name, sub_dir)
  write_summary_table(ss$overall_d, ss$origin_d, ss$sub_d, sub_dir)
}

cat("\nDone. Output in:", OUT_DIR, "\n")
