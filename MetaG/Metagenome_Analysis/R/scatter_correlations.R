#!/usr/bin/env Rscript
# scatter_correlations.R
# Scatter plots of metagenome protein richness and CAZyme richness vs.
# environmental, plant, and fungal predictors from stake_data.csv.
# Points colored by stand type; each plot includes an OLS fit with 95% CI.
# Also writes a formatted summary table (HTML + CSV) per subset folder.
#
# Output folders under figures/scatterplots/:
#   All_StandTypes/
#   No_Ash/
#   No_OakOutlier/        (excludes stake 04-12)
#   No_Ash_No_OakOutlier/

library(readr)
library(dplyr)
library(stringr)

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJECT_DIR <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun"
SUMMARY_TSV <- file.path(PROJECT_DIR, "MetaG/Metagenome_Analysis/data/summary_stats.tsv")
STAKE_CSV   <- file.path(PROJECT_DIR, "data/stake_data.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "MetaG/Metagenome_Analysis/figures/scatter_correlations")
# ─────────────────────────────────────────────────────────────────────────────

# ── Data ──────────────────────────────────────────────────────────────────────
summary_stats <- read_tsv(SUMMARY_TSV, show_col_types = FALSE) |>
  mutate(stake = str_extract(sample, "(?<=GEO-)\\d+-\\d+"))

stake_data <- read_csv(STAKE_CSV, show_col_types = FALSE)

df <- summary_stats |>
  left_join(stake_data, by = "stake") |>
  rename(
    protein_richness = genes_predicted,
    cazyme_richness  = genes_with_CAZy
  )

cat("Samples joined:", nrow(df), "\n")
cat("Stand types:   ", paste(sort(unique(df$stand_type)), collapse = ", "), "\n")

# ── Colors ────────────────────────────────────────────────────────────────────
source("R/00_config.R")
STAND_ORDER <- c("pine", "oak", "mixed", "ash")

# ── Oak outlier ───────────────────────────────────────────────────────────────
# Stake 04-12 has protein_richness ~2x and CAZyme ~3x the next oak sample
OAK_OUTLIER_STAKE <- "04-12"

# ── Augment df: 2024 VWC average, ITS copies, guild relative abundances ───────
vwc_2024_cols   <- grep("^vwc_2024-", names(df), value = TRUE)
df$vwc_2024_avg <- rowMeans(df[, vwc_2024_cols, drop = FALSE], na.rm = TRUE)
df$vwc_2024_avg[!is.finite(df$vwc_2024_avg)] <- NA_real_

its_qpcr_raw <- read.csv(PATH_ITS_QPCR, check.names = FALSE) |>
  transform(stake      = sprintf("%02d-%02d", Column, Row),
            its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) |>
  subset(select = c(stake, its_copies))
df <- merge(df, its_qpcr_raw, by = "stake", all.x = TRUE)

its_clean_raw <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
guild_pct <- its_clean_raw |>
  (\(d) {
    d$is_sap      <- grepl("saprotroph",       d$primary_lifestyle, ignore.case = TRUE) & !is.na(d$primary_lifestyle)
    d$is_ecto     <- !is.na(d$primary_lifestyle) & d$primary_lifestyle == "ectomycorrhizal"
    d$is_pathogen <- !is.na(d$primary_lifestyle) & d$primary_lifestyle == "plant_pathogen"
    aggregate(cbind(total = read_count,
                    sap   = read_count * is_sap,
                    ecto  = read_count * is_ecto,
                    path  = read_count * is_pathogen) ~ stake,
              data = d, FUN = sum, na.rm = TRUE)
  })() |>
  transform(sap_pct      = sap  / total,
            ecto_pct     = ecto / total,
            pathogen_pct = path / total) |>
  subset(select = c(stake, sap_pct, ecto_pct, pathogen_pct))
df <- merge(df, guild_pct, by = "stake", all.x = TRUE)

# ── Predictor lists ───────────────────────────────────────────────────────────
env_vars <- list(
  list(var = "vwc_2024_avg",    lab = "VWC (2024 average)"),
  list(var = "vwc_2026-06-15",  lab = "VWC (2026-06-15)"),
  list(var = "CN_ratio",        lab = "Carbon:Nitrogen Ratio"),
  list(var = "pH",              lab = "Soil pH")
)

plant_vars <- list(
  list(var = "total_basal_area_cm2_per_m2",   lab = "Total Basal Area (cm2 per m2)"),
  list(var = "EM_percent_basal_area",          lab = "EM Trees (% Basal Area)"),
  list(var = "basal_area_cm2_per_m2_AM",       lab = "AM Basal Area (cm2 per m2)"),
  list(var = "tree_diversity_by_basal_area",   lab = "Tree Diversity by Basal Area"),
  list(var = "total_stems_per_m2",             lab = "Total Stems (per m2)"),
  list(var = "tree_diversity_by_stem_density", lab = "Tree Diversity by Stem Density"),
  list(var = "EM_percent_stems_per_m2",        lab = "EM Stems (% of Total)"),
  list(var = "stems_per_m2_AM",                lab = "AM Stems (per m2)"),
  list(var = "herb_richness",                  lab = "Herbaceous Richness")
)

fungal_vars <- list(
  list(var = "its_copies",             lab = "ITS Copies (qPCR)"),
  list(var = "ITS_OTU_richness",       lab = "ITS OTU Richness"),
  list(var = "EMF_OTU_richness",       lab = "EMF OTU Richness"),
  list(var = "saprotroph_OTU_richness",lab = "Saprotroph OTU Richness"),
  list(var = "sap_pct",                lab = "Saprotroph Relative Abundance"),
  list(var = "ecto_pct",               lab = "Ectomycorrhizal Relative Abundance"),
  list(var = "pathogen_pct",           lab = "Plant Pathogen Relative Abundance")
)

response_vars <- list(
  list(var = "protein_richness", lab = "Predicted Protein Richness (genes)"),
  list(var = "cazyme_richness",  lab = "CAZyme Richness (genes)")
)

# ── Scatter + lm drawing function ─────────────────────────────────────────────
# Draws one plot to the currently open device.
# xaxs="i" suppresses R's default 4% axis expansion so the CI ribbon
# (which spans plot_xlim exactly) reaches the visible plot edges.
draw_scatter <- function(x_var, y_var, xlab, ylab, data, colors) {
  x   <- data[[x_var]]
  y   <- data[[y_var]]
  col <- colors[data$stand_type]

  ok  <- is.finite(x) & is.finite(y)
  xf  <- x[ok];  yf <- y[ok];  cf <- col[ok]

  if (sum(ok) < 4) {
    message("  Skipping (too few points): ", x_var)
    return(invisible(FALSE))
  }

  xlim      <- range(xf);  xpad <- diff(xlim) * 0.08
  ylim      <- range(yf);  ypad <- diff(ylim) * 0.08
  plot_xlim <- xlim + c(-xpad, xpad)
  plot_ylim <- ylim + c(-ypad, ypad)

  fit  <- lm(yf ~ xf)
  xseq <- seq(plot_xlim[1], plot_xlim[2], length.out = 300)
  ci   <- predict(fit, newdata = data.frame(xf = xseq), interval = "confidence")

  r2   <- summary(fit)$r.squared
  pval <- summary(fit)$coefficients[2, 4]
  plab <- if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)

  sig       <- pval < 0.05
  line_col  <- if (sig) "grey10"  else "grey60"
  ci_alpha  <- if (sig) 0.30      else 0.10

  par(mar = c(4.5, 4.5, 1.5, 1.5))
  plot(xf, yf,
       xlim = plot_xlim,
       ylim = plot_ylim,
       xaxs = "i", yaxs = "i",
       col  = cf, pch = 16, cex = 1.1,
       xlab = xlab, ylab = ylab,
       bty  = "o", las = 1)

  polygon(c(xseq, rev(xseq)),
          c(ci[, "lwr"], rev(ci[, "upr"])),
          col = adjustcolor("grey40", alpha.f = ci_alpha), border = NA)
  abline(fit, col = line_col, lwd = 1.5)

  legend("topright",
         legend = c(sprintf("R2 = %.3f", r2), plab),
         bty = "n", cex = 0.85)

  present <- STAND_ORDER[STAND_ORDER %in% unique(data$stand_type[ok])]
  legend("topleft",
         legend = present,
         fill   = colors[present],
         border = NA, bty = "n", cex = 0.8, title = "Stand type")

  invisible(TRUE)
}

# ── PDF summary table ─────────────────────────────────────────────────────────
# Pure base-R: no packages beyond what is already loaded.
# Draws a landscape table with a two-row spanning header, group section rows,
# alternating row shading, and bold red text for significant results.

write_pdf_table <- function(tbl, sub_name, out_dir) {
  # Build the ordered display list (group header rows + data rows)
  display <- list()
  cur_type <- ""
  for (i in seq_len(nrow(tbl))) {
    r <- tbl[i, ]
    if (r$Variable_Type != cur_type) {
      cur_type <- r$Variable_Type
      display[[length(display) + 1]] <- list(kind = "group", label = cur_type)
    }
    fmt_stat <- function(r2, p) {
      if (is.na(r2)) return(list(r2 = "—", p = "—"))
      stars <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
      list(r2 = sprintf("%.3f", r2), p = sprintf("%.4f%s", p, stars))
    }
    ps <- fmt_stat(r$Protein_R2, r$Protein_p)
    cs <- fmt_stat(r$CAZyme_R2,  r$CAZyme_p)
    display[[length(display) + 1]] <- list(
      kind     = "data",
      var      = r$Variable,
      prot_r2  = ps$r2, prot_p = ps$p, prot_n = as.character(r$Protein_n),
      caz_r2   = cs$r2, caz_p  = cs$p, caz_n  = as.character(r$CAZyme_n),
      prot_sig = !is.na(r$Protein_p) && r$Protein_p < 0.05,
      caz_sig  = !is.na(r$CAZyme_p)  && r$CAZyme_p  < 0.05
    )
  }

  # Layout constants
  n_rows_total <- length(display) + 2   # +2 for the two header rows
  # Column left-edge x positions (normalised 0–1):
  #   Variable | Prot R2 | Prot p | Prot n | CAZ R2 | CAZ p | CAZ n | right edge
  cx        <- c(0.01, 0.40, 0.51, 0.62, 0.68, 0.79, 0.90, 0.97)
  y_top     <- 0.95
  y_tab_bot <- 0.10   # table body ends here; footer sits below
  y_foot    <- 0.02   # footer text baseline
  rh        <- (y_top - y_tab_bot) / n_rows_total

  pdf(file.path(out_dir, "summary_table.pdf"), width = 11, height = 8.5)
  par(mar = c(1.5, 0.5, 1.5, 0.5))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  mtext(paste("Correlation Summary:", sub_name), side = 3, line = 0,
        cex = 1.05, font = 2, adj = 0)

  y <- y_top

  # ── Spanning group-label header row ──────────────────────────────────────
  rect(0, y - rh, 1, y, col = "#e0e0e0", border = NA)
  # "Protein Richness" label centred over its three columns
  mid_prot <- (cx[2] + cx[4]) / 2
  mid_caz  <- (cx[5] + cx[7]) / 2
  text(mid_prot, y - rh / 2, "Protein Richness",
       adj = c(0.5, 0.5), cex = 0.76, font = 2)
  text(mid_caz,  y - rh / 2, "CAZyme Richness",
       adj = c(0.5, 0.5), cex = 0.76, font = 2)
  # Underlines beneath span labels
  segments(cx[2], y - rh * 0.2, cx[4], y - rh * 0.2, col = "grey50", lwd = 0.7)
  segments(cx[5], y - rh * 0.2, cx[7], y - rh * 0.2, col = "grey50", lwd = 0.7)
  y <- y - rh

  # ── Column-name header row ────────────────────────────────────────────────
  rect(0, y - rh, 1, y, col = "#e0e0e0", border = NA)
  col_names <- c("Variable", "R²", "p-value", "n",
                 "R²", "p-value", "n")
  for (j in seq_along(col_names)) {
    text(cx[j] + 0.004, y - rh / 2, col_names[j],
         adj = c(0, 0.5), cex = 0.73, font = 2)
  }
  segments(0, y - rh, 1, y - rh, col = "grey40", lwd = 0.8)
  y <- y - rh

  # ── Data and group-header rows ────────────────────────────────────────────
  i_data <- 0L
  for (dr in display) {
    if (dr$kind == "group") {
      rect(0, y - rh, 1, y, col = "#dce8f5", border = NA)
      text(cx[1] + 0.004, y - rh / 2, dr$label,
           adj = c(0, 0.5), cex = 0.78, font = 3)
    } else {
      i_data <- i_data + 1L
      rect(0, y - rh, 1, y,
           col = if (i_data %% 2L == 0L) "#f5f5f5" else "white",
           border = NA)

      text(cx[1] + 0.004, y - rh / 2, dr$var, adj = c(0, 0.5), cex = 0.70)

      pc <- if (dr$prot_sig) "#990000" else "black"
      pf <- if (dr$prot_sig) 2L else 1L
      text(cx[2] + 0.004, y - rh / 2, dr$prot_r2,
           adj = c(0, 0.5), cex = 0.70, col = pc, font = pf)
      text(cx[3] + 0.004, y - rh / 2, dr$prot_p,
           adj = c(0, 0.5), cex = 0.70, col = pc, font = pf)
      text(cx[4] + 0.004, y - rh / 2, dr$prot_n,
           adj = c(0, 0.5), cex = 0.70)

      cc <- if (dr$caz_sig) "#990000" else "black"
      cf <- if (dr$caz_sig) 2L else 1L
      text(cx[5] + 0.004, y - rh / 2, dr$caz_r2,
           adj = c(0, 0.5), cex = 0.70, col = cc, font = cf)
      text(cx[6] + 0.004, y - rh / 2, dr$caz_p,
           adj = c(0, 0.5), cex = 0.70, col = cc, font = cf)
      text(cx[7] + 0.004, y - rh / 2, dr$caz_n,
           adj = c(0, 0.5), cex = 0.70)
    }
    segments(0, y - rh, 1, y - rh, col = "grey82", lwd = 0.3)
    y <- y - rh
  }

  # Outer border around table body (y has descended to y_tab_bot after all rows)
  rect(0, y_tab_bot, 1, y_top, border = "grey40", lwd = 0.6)

  # Footer — sits below the table, never inside it
  text(0.01, y_foot,
       "* p < 0.05   ** p < 0.01   *** p < 0.001     Bold red = significant (p < 0.05)",
       adj = c(0, 0), cex = 0.64, col = "grey40")

  dev.off()
  message("  Wrote PDF table")
}

# ── Summary table helpers ──────────────────────────────────────────────────────

# Compute R2, p-value, n for one predictor x response pair
lm_stats <- function(x_var, y_var, data) {
  x  <- data[[x_var]];  y <- data[[y_var]]
  ok <- is.finite(x) & is.finite(y)
  n  <- sum(ok)
  if (n < 4) return(list(r2 = NA_real_, pval = NA_real_, n = n))
  fit  <- lm(y[ok] ~ x[ok])
  r2   <- summary(fit)$r.squared
  pval <- summary(fit)$coefficients[2, 4]
  list(r2 = r2, pval = pval, n = n)
}

fmt_p <- function(p) {
  if (is.na(p)) return("&mdash;")
  stars <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
  sprintf("%.4f%s", p, stars)
}

fmt_r2 <- function(r2) {
  if (is.na(r2)) "&mdash;" else sprintf("%.3f", r2)
}

write_summary_table <- function(data, sub_name, out_dir) {
  var_groups <- list(
    list(type = "Abiotic",  vars = env_vars),
    list(type = "Plant",    vars = plant_vars),
    list(type = "Fungal",   vars = fungal_vars)
  )

  # Build long data frame of stats
  rows <- list()
  for (grp in var_groups) {
    for (pred in grp$vars) {
      s_prot <- lm_stats(pred$var, "protein_richness", data)
      s_caz  <- lm_stats(pred$var, "cazyme_richness",  data)
      rows[[length(rows) + 1]] <- data.frame(
        Variable_Type   = grp$type,
        Variable        = pred$lab,
        Protein_R2      = round(s_prot$r2,   3),
        Protein_p       = round(s_prot$pval, 4),
        Protein_n       = s_prot$n,
        CAZyme_R2       = round(s_caz$r2,    3),
        CAZyme_p        = round(s_caz$pval,  4),
        CAZyme_n        = s_caz$n,
        stringsAsFactors = FALSE
      )
    }
  }
  tbl <- do.call(rbind, rows)

  # ── CSV ───────────────────────────────────────────────────────────────────
  write.csv(tbl, file.path(out_dir, "summary_table.csv"), row.names = FALSE)

  # ── HTML ──────────────────────────────────────────────────────────────────
  th <- function(...) paste0("<th>", ..., "</th>")
  td <- function(x, cls = "") {
    if (cls != "") paste0('<td class="', cls, '">', x, "</td>")
    else           paste0("<td>", x, "</td>")
  }

  # Header row
  header <- paste0(
    "<tr>",
    th("Variable"),
    th("Protein R<sup>2</sup>"), th("Protein <i>p</i>"), th("n"),
    th("CAZyme R<sup>2</sup>"),  th("CAZyme <i>p</i>"),  th("n"),
    "</tr>"
  )

  body_rows <- character(0)
  current_type <- ""
  for (i in seq_len(nrow(tbl))) {
    r <- tbl[i, ]
    if (r$Variable_Type != current_type) {
      current_type <- r$Variable_Type
      body_rows <- c(body_rows,
        sprintf('<tr><td colspan="7" class="group-hdr">%s</td></tr>', current_type))
    }
    prot_sig <- !is.na(r$Protein_p) && r$Protein_p < 0.05
    caz_sig  <- !is.na(r$CAZyme_p)  && r$CAZyme_p  < 0.05
    body_rows <- c(body_rows, paste0(
      "<tr>",
      td(r$Variable),
      td(fmt_r2(r$Protein_R2), if (prot_sig) "sig" else ""),
      td(fmt_p(r$Protein_p),   if (prot_sig) "sig" else ""),
      td(r$Protein_n),
      td(fmt_r2(r$CAZyme_R2),  if (caz_sig)  "sig" else ""),
      td(fmt_p(r$CAZyme_p),    if (caz_sig)  "sig" else ""),
      td(r$CAZyme_n),
      "</tr>"
    ))
  }

  html <- sprintf('<!DOCTYPE html>
<html><head><meta charset="UTF-8">
<title>Correlation Summary — %s</title>
<style>
  body  { font-family: Arial, sans-serif; font-size: 13px; margin: 24px; }
  h2    { margin-bottom: 4px; }
  p.sub { color: #555; margin-top: 0; font-size: 12px; }
  table { border-collapse: collapse; width: 100%%; max-width: 860px; }
  th, td { border: 1px solid #ccc; padding: 5px 10px; text-align: left; }
  th     { background: #f0f0f0; }
  .group-hdr { background: #dce8f5; font-weight: bold; font-style: italic;
               letter-spacing: 0.04em; }
  .sig  { font-weight: bold; color: #b00; }
  tfoot td { font-size: 11px; color: #555; border: none; padding-top: 6px; }
</style></head><body>
<h2>Correlation Summary &mdash; %s</h2>
<p class="sub">Response variables: Predicted Protein Richness and CAZyme Richness.
Predictors fit by OLS; 95%% CI shown on scatter plots.<br>
* p &lt; 0.05 &nbsp; ** p &lt; 0.01 &nbsp; *** p &lt; 0.001</p>
<table>
<thead>%s</thead>
<tbody>%s</tbody>
<tfoot><tr><td colspan="7">n = observations with complete data for that predictor pair.</td></tr></tfoot>
</table>
</body></html>',
    sub_name, sub_name,
    header,
    paste(body_rows, collapse = "\n")
  )

  writeLines(html, file.path(out_dir, "summary_table.html"))

  write_pdf_table(tbl, sub_name, out_dir)
  message("  Wrote summary table (CSV, HTML, PDF)")
}

# ── Master multi-panel figure ─────────────────────────────────────────────────
# One PDF per response variable per subset: 3 rows (Abiotic / Plant / Fungal),
# 7 columns.  Only the leftmost panel in each row carries the y-axis label and
# tick marks.  A single legend occupies panel 4 (after the 3 Abiotic plots).
# Y-axis range is shared globally across all panels.
#
# layout matrix (21 numbered panels + blank cells = 0):
#   Row 1  [1  2  3  4  5  0  0  0  0]  ← Abiotic (4) + legend + 4 blank
#   Row 2  [6  7  8  9 10 11 12 13 14]  ← Plant (9)
#   Row 3  [15 16 17 18 19 20 21  0  0] ← Fungal (7) + 2 blank

write_master_figure <- function(resp_var, resp_lab, data, colors, sub_name, out_dir) {
  y_all <- data[[resp_var]][is.finite(data[[resp_var]])]
  if (length(y_all) < 2) return(invisible(NULL))
  ypad        <- diff(range(y_all)) * 0.10
  global_ylim <- range(y_all) + c(-ypad, ypad)

  mat <- rbind(
    c( 1,  2,  3,  4,  5,  0,  0,  0,  0),
    c( 6,  7,  8,  9, 10, 11, 12, 13, 14),
    c(15, 16, 17, 18, 19, 20, 21,  0,  0)
  )

  out_pdf <- file.path(out_dir, paste0(resp_var, "_master_figure.pdf"))
  pdf(out_pdf, width = 18, height = 9)
  layout(mat, widths = c(1.4, rep(1, 8)), heights = rep(1, 3))

  draw_panel <- function(pred, is_leftmost, row_label = NULL) {
    xv  <- data[[pred$var]]
    yv  <- data[[resp_var]]
    ok  <- is.finite(xv) & is.finite(yv)
    xf  <- xv[ok]; yf <- yv[ok]; cf <- colors[data$stand_type[ok]]

    if (sum(ok) < 4) {
      par(mar = c(3.2, if (is_leftmost) 4.2 else 0.8, 2.5, 0.5))
      plot.new()
      return(invisible(FALSE))
    }

    xlim      <- range(xf);  xpad <- diff(xlim) * 0.08
    plot_xlim <- xlim + c(-xpad, xpad)

    fit  <- lm(yf ~ xf)
    xseq <- seq(plot_xlim[1], plot_xlim[2], length.out = 300)
    ci   <- predict(fit, newdata = data.frame(xf = xseq), interval = "confidence")

    r2   <- summary(fit)$r.squared
    pval <- summary(fit)$coefficients[2, 4]
    plab <- if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)

    sig      <- pval < 0.05
    line_col <- if (sig) "grey10" else "grey60"
    ci_alpha <- if (sig) 0.30     else 0.10

    par(mar = c(4.5, if (is_leftmost) 4.2 else 0.8, 2.5, 0.5))
    plot(xf, yf,
         xlim     = plot_xlim, ylim = global_ylim,
         xaxs     = "i",       yaxs = "i",
         col      = cf, pch = 16, cex = 0.85,
         xlab     = pred$lab,
         ylab     = if (is_leftmost) resp_lab else "",
         yaxt     = if (is_leftmost) "s" else "n",
         bty      = "o", las = 1,
         cex.axis = 0.70, cex.lab = 0.80)

    polygon(c(xseq, rev(xseq)),
            c(ci[, "lwr"], rev(ci[, "upr"])),
            col = adjustcolor("grey40", alpha.f = ci_alpha), border = NA)
    abline(fit, col = line_col, lwd = 1.2)

    legend("topright",
           legend = c(sprintf("R2=%.3f", r2), plab),
           bty = "n", cex = 0.60)

    if (!is.null(row_label)) {
      mtext(row_label, side = 3, line = 1.2, cex = 0.80, font = 2, adj = 0)
    }
    invisible(TRUE)
  }

  # ── Abiotic row ──────────────────────────────────────────────────────────
  for (i in seq_along(env_vars)) {
    draw_panel(env_vars[[i]],
               is_leftmost = (i == 1L),
               row_label   = if (i == 1L) "Abiotic" else NULL)
  }

  # ── Legend panel (panel 5, after 4 abiotic plots) ────────────────────────
  par(mar = c(3.2, 0.5, 2.5, 0.5))
  plot.new()
  present <- STAND_ORDER[STAND_ORDER %in%
               unique(data$stand_type[is.finite(data[[resp_var]])])]
  legend("center",
         legend     = present,
         fill       = colors[present],
         border     = NA, bty = "n",
         cex        = 0.90, title = "Stand type",
         title.font = 2)

  # ── Plant row ────────────────────────────────────────────────────────────
  for (i in seq_along(plant_vars)) {
    draw_panel(plant_vars[[i]],
               is_leftmost = (i == 1L),
               row_label   = if (i == 1L) "Plant" else NULL)
  }

  # ── Fungal row ───────────────────────────────────────────────────────────
  for (i in seq_along(fungal_vars)) {
    draw_panel(fungal_vars[[i]],
               is_leftmost = (i == 1L),
               row_label   = if (i == 1L) "Fungal" else NULL)
  }

  dev.off()
  message("  Wrote master figure: ", basename(out_pdf))
}

# ── Subset definitions ────────────────────────────────────────────────────────
subsets <- list(
  list(name = "with_ash",             data = df),
  list(name = "without_ash",          data = df[!is.na(df$stand_type) &
                                                   df$stand_type != "ash", ]),
  list(name = "No_OakOutlier",        data = df[!is.na(df$stand_type) &
                                                   df$stake != OAK_OUTLIER_STAKE, ]),
  list(name = "No_Ash_No_OakOutlier", data = df[!is.na(df$stand_type) &
                                                   df$stand_type != "ash" &
                                                   df$stake != OAK_OUTLIER_STAKE, ])
)

# ── Main output loop ──────────────────────────────────────────────────────────
for (sub in subsets) {
  sub_dir <- file.path(OUT_DIR, sub$name)
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\n── Subset:", sub$name, "(n =", nrow(sub$data), "samples) ──\n")

  for (resp in response_vars) {
    out_pdf <- file.path(sub_dir, paste0(resp$var, "_correlations.pdf"))
    pdf(out_pdf, width = 6, height = 5)

    for (pred in env_vars) {
      draw_scatter(pred$var, resp$var, pred$lab, resp$lab, sub$data, STAND_COLORS)
    }
    for (pred in plant_vars) {
      draw_scatter(pred$var, resp$var, pred$lab, resp$lab, sub$data, STAND_COLORS)
    }
    for (pred in fungal_vars) {
      draw_scatter(pred$var, resp$var, pred$lab, resp$lab, sub$data, STAND_COLORS)
    }

    dev.off()
    message("Wrote: ", file.path(sub$name, basename(out_pdf)))
  }

  write_summary_table(sub$data, sub$name, sub_dir)

  for (resp in response_vars) {
    write_master_figure(resp$var, resp$lab, sub$data, STAND_COLORS, sub$name, sub_dir)
  }
}

cat("\nDone. Output in:", OUT_DIR, "\n")
