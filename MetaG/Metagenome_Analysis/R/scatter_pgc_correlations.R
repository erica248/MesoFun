#!/usr/bin/env Rscript
# scatter_pgc_correlations.R
# Equivalent of scatter_correlations.R but using CAZy pseudo-genome counts (pgc)
# as response variables: Total, Plant Biomass, Fungal Biomass, Bacterial Biomass.
# Same predictor sets (abiotic, plant, fungal) and same subset logic.
#
# Output: figures/scatterplots_pgc/<subset>/<response>_*.pdf + summary tables

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

OUT_DIR <- file.path(FIG_DIR, "scatter_pgc_correlations")

# ── Load CAZy data and compute aggregate pgc per sample x origin ───────────────

cazy_long_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

ORIGINS <- c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass")

total_pgc <- cazy_long_v2 %>%
  filter(origin %in% ORIGINS) %>%
  distinct(sample, family, stand_type, count, orthodb_geo_mean) %>%
  group_by(sample, stand_type) %>%
  summarise(total_pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop")

origin_pgc <- cazy_long_v2 %>%
  filter(origin %in% ORIGINS) %>%
  distinct(sample, family, stand_type, origin, count, orthodb_geo_mean) %>%
  group_by(sample, stand_type, origin) %>%
  summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop") %>%
  pivot_wider(names_from = origin, values_from = pgc, values_fill = 0) %>%
  rename(plant_pgc    = `Plant Biomass`,
         fungal_pgc   = `Fungal Biomass`,
         bacterial_pgc = `Bacterial Biomass`)

pgc_df <- total_pgc %>%
  left_join(origin_pgc, by = c("sample", "stand_type")) %>%
  mutate(stake = str_extract(sample, "\\d{2}-\\d{2}"))

# ── Join stake predictor data ──────────────────────────────────────────────────

stake_data <- read.csv(PATH_STAKE_DATA, check.names = FALSE)
df <- pgc_df %>%
  left_join(stake_data %>% select(-any_of("stand_type")), by = "stake")

cat("Samples:", nrow(df), "\n")
cat("Stand types:", paste(sort(unique(df$stand_type)), collapse = ", "), "\n")

# ── Augment df: 2024 VWC average, ITS copies, guild relative abundances ───────
vwc_2024_cols   <- grep("^vwc_2024-", names(df), value = TRUE)
df$vwc_2024_avg <- rowMeans(df[, vwc_2024_cols, drop = FALSE], na.rm = TRUE)
df$vwc_2024_avg[!is.finite(df$vwc_2024_avg)] <- NA_real_

its_qpcr_raw <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)
df <- df %>% left_join(its_qpcr_raw, by = "stake")

its_clean_raw <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
guild_pct <- its_clean_raw %>%
  mutate(is_sap      = grepl("saprotroph", primary_lifestyle, ignore.case = TRUE) & !is.na(primary_lifestyle),
         is_ecto     = !is.na(primary_lifestyle) & primary_lifestyle == "ectomycorrhizal",
         is_pathogen = !is.na(primary_lifestyle) & primary_lifestyle == "plant_pathogen") %>%
  group_by(stake) %>%
  summarise(total        = sum(read_count, na.rm = TRUE),
            sap_pct      = sum(read_count * is_sap,      na.rm = TRUE) / total,
            ecto_pct     = sum(read_count * is_ecto,     na.rm = TRUE) / total,
            pathogen_pct = sum(read_count * is_pathogen, na.rm = TRUE) / total,
            .groups = "drop") %>%
  select(stake, sap_pct, ecto_pct, pathogen_pct)
df <- df %>% left_join(guild_pct, by = "stake")

# ── Predictor lists (mirrors scatter_correlations.R) ──────────────────────────

env_vars <- list(
  list(var = "vwc_2024_avg",    lab = "VWC (2024 average)"),
  list(var = "vwc_2026-06-15",  lab = "VWC (2026-06-15)"),
  list(var = "CN_ratio",        lab = "C:N Ratio"),
  list(var = "pH",              lab = "Soil pH")
)

plant_vars <- list(
  list(var = "total_basal_area_cm2_per_m2",   lab = "Total Basal Area (cm²/m²)"),
  list(var = "EM_percent_basal_area",          lab = "EM Trees (% Basal Area)"),
  list(var = "basal_area_cm2_per_m2_AM",       lab = "AM Basal Area (cm²/m²)"),
  list(var = "tree_diversity_by_basal_area",   lab = "Tree Diversity (BA)"),
  list(var = "total_stems_per_m2",             lab = "Total Stems (per m²)"),
  list(var = "tree_diversity_by_stem_density", lab = "Tree Diversity (Stems)"),
  list(var = "EM_percent_stems_per_m2",        lab = "EM Stems (%)"),
  list(var = "stems_per_m2_AM",                lab = "AM Stems (per m²)"),
  list(var = "herb_richness",                  lab = "Herb Richness")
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
  list(var = "total_pgc",      lab = "Total CAZy (pseudo-genome counts)"),
  list(var = "plant_pgc",      lab = "Plant Biomass CAZy (pgc)"),
  list(var = "fungal_pgc",     lab = "Fungal Biomass CAZy (pgc)"),
  list(var = "bacterial_pgc",  lab = "Bacterial Biomass CAZy (pgc)")
)

STAND_ORDER  <- c("pine", "oak", "mixed", "ash")
OAK_OUTLIER_STAKE <- "04-12"

# ── Scatter drawing function ───────────────────────────────────────────────────

draw_scatter <- function(x_var, y_var, xlab, ylab, data) {
  x   <- data[[x_var]];  y <- data[[y_var]]
  col <- STAND_COLORS[data$stand_type]
  ok  <- is.finite(x) & is.finite(y)
  xf  <- x[ok]; yf <- y[ok]; cf <- col[ok]
  if (sum(ok) < 4) { message("  Skipping: ", x_var); return(invisible(FALSE)) }

  xlim      <- range(xf); xpad <- diff(xlim) * 0.08
  ylim      <- range(yf); ypad <- diff(ylim) * 0.08
  plot_xlim <- xlim + c(-xpad, xpad)
  plot_ylim <- ylim + c(-ypad, ypad)

  fit  <- lm(yf ~ xf)
  xseq <- seq(plot_xlim[1], plot_xlim[2], length.out = 300)
  ci   <- predict(fit, newdata = data.frame(xf = xseq), interval = "confidence")
  r2   <- summary(fit)$r.squared
  pval <- summary(fit)$coefficients[2, 4]
  plab <- if (pval < 0.001) "p < 0.001" else sprintf("p = %.3f", pval)

  sig      <- pval < 0.05
  line_col <- if (sig) "grey10" else "grey60"
  ci_alpha <- if (sig) 0.30     else 0.10

  par(mar = c(4.5, 4.5, 1.5, 1.5))
  plot(xf, yf, xlim = plot_xlim, ylim = plot_ylim,
       xaxs = "i", yaxs = "i",
       col = cf, pch = 16, cex = 1.1,
       xlab = xlab, ylab = ylab, bty = "o", las = 1)
  polygon(c(xseq, rev(xseq)), c(ci[, "lwr"], rev(ci[, "upr"])),
          col = adjustcolor("grey40", alpha.f = ci_alpha), border = NA)
  abline(fit, col = line_col, lwd = 1.5)
  legend("topright", legend = c(sprintf("R²=%.3f", r2), plab), bty = "n", cex = 0.85)
  present <- STAND_ORDER[STAND_ORDER %in% unique(data$stand_type[ok])]
  legend("topleft", legend = present, fill = STAND_COLORS[present],
         border = NA, bty = "n", cex = 0.80, title = "Stand type")
  invisible(TRUE)
}

# ── OLS stats helper ──────────────────────────────────────────────────────────

lm_stats <- function(x_var, y_var, data) {
  x <- data[[x_var]]; y <- data[[y_var]]
  ok <- is.finite(x) & is.finite(y); n <- sum(ok)
  if (n < 4) return(list(r2 = NA_real_, pval = NA_real_, n = n))
  fit  <- lm(y[ok] ~ x[ok])
  list(r2 = summary(fit)$r.squared, pval = summary(fit)$coefficients[2, 4], n = n)
}

# ── Summary table (CSV only) ───────────────────────────────────────────────────

write_summary_csv <- function(data, out_dir) {
  var_groups <- list(
    list(type = "Abiotic", vars = env_vars),
    list(type = "Plant",   vars = plant_vars),
    list(type = "Fungal",  vars = fungal_vars)
  )
  rows <- list()
  for (grp in var_groups) {
    for (pred in grp$vars) {
      row <- data.frame(Variable_Type = grp$type, Variable = pred$lab,
                        stringsAsFactors = FALSE)
      for (resp in response_vars) {
        s <- lm_stats(pred$var, resp$var, data)
        row[[paste0(resp$var, "_R2")]]  <- round(s$r2,   3)
        row[[paste0(resp$var, "_p")]]   <- round(s$pval, 4)
        row[[paste0(resp$var, "_n")]]   <- s$n
      }
      rows[[length(rows) + 1]] <- row
    }
  }
  tbl <- do.call(rbind, rows)
  write.csv(tbl, file.path(out_dir, "summary_table.csv"), row.names = FALSE)
  message("  Wrote summary_table.csv")
}

# ── Master multi-panel figure ──────────────────────────────────────────────────
# Layout: 3 rows (Abiotic/Plant/Fungal) x 7 cols + 1 legend cell
# Same structure as scatter_correlations.R write_master_figure

write_master_figure <- function(resp_var, resp_lab, data, sub_name, out_dir) {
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
  layout(mat, widths = c(1.25, rep(1, 8)), heights = rep(1, 3))

  draw_panel <- function(pred, is_leftmost, row_label = NULL) {
    xv <- data[[pred$var]]; yv <- data[[resp_var]]
    ok <- is.finite(xv) & is.finite(yv)
    xf <- xv[ok]; yf <- yv[ok]; cf <- STAND_COLORS[data$stand_type[ok]]

    if (sum(ok) < 4) {
      par(mar = c(4.5, if (is_leftmost) 4.2 else 0.8, 2.5, 0.5))
      plot.new(); return(invisible(FALSE))
    }

    xlim <- range(xf); xpad <- diff(xlim) * 0.08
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
         xlim = plot_xlim, ylim = global_ylim,
         xaxs = "i", yaxs = "i",
         col = cf, pch = 16, cex = 0.85,
         xlab = pred$lab,
         ylab = if (is_leftmost) resp_lab else "",
         yaxt = if (is_leftmost) "s" else "n",
         bty = "o", las = 1, cex.axis = 0.70, cex.lab = 0.80)
    polygon(c(xseq, rev(xseq)), c(ci[, "lwr"], rev(ci[, "upr"])),
            col = adjustcolor("grey40", alpha.f = ci_alpha), border = NA)
    abline(fit, col = line_col, lwd = 1.2)
    legend("topright", legend = c(sprintf("R²=%.3f", r2), plab),
           bty = "n", cex = 0.60)
    if (!is.null(row_label))
      mtext(row_label, side = 3, line = 1.2, cex = 0.80, font = 2, adj = 0)
    invisible(TRUE)
  }

  for (i in seq_along(env_vars))
    draw_panel(env_vars[[i]], i == 1L, if (i == 1L) "Abiotic" else NULL)

  par(mar = c(4.5, 0.5, 2.5, 0.5)); plot.new()
  present <- STAND_ORDER[STAND_ORDER %in%
               unique(data$stand_type[is.finite(data[[resp_var]])])]
  legend("center", legend = present, fill = STAND_COLORS[present],
         border = NA, bty = "n", cex = 0.90,
         title = "Stand type", title.font = 2)

  for (i in seq_along(plant_vars))
    draw_panel(plant_vars[[i]], i == 1L, if (i == 1L) "Plant" else NULL)

  for (i in seq_along(fungal_vars))
    draw_panel(fungal_vars[[i]], i == 1L, if (i == 1L) "Fungal" else NULL)

  dev.off()
  message("  Wrote master figure: ", basename(out_pdf))
}

# ── Subset definitions ────────────────────────────────────────────────────────

pine_oak_mixed <- df$stand_type %in% c("pine", "oak", "mixed")

subsets <- list(
  list(name = "with_ash",             data = df),
  list(name = "without_ash",          data = df[!is.na(df$stand_type) & pine_oak_mixed, ]),
  list(name = "No_OakOutlier",        data = df[!is.na(df$stake) &
                                                   df$stake != OAK_OUTLIER_STAKE, ]),
  list(name = "No_Ash_No_OakOutlier", data = df[!is.na(df$stand_type) & pine_oak_mixed &
                                                   !is.na(df$stake) &
                                                   df$stake != OAK_OUTLIER_STAKE, ])
)

# ── Main output loop ───────────────────────────────────────────────────────────

for (sub in subsets) {
  sub_dir <- file.path(OUT_DIR, sub$name)
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  cat("\n── Subset:", sub$name, "(n =", nrow(sub$data), "samples) ──\n")

  for (resp in response_vars) {
    out_pdf <- file.path(sub_dir, paste0(resp$var, "_correlations.pdf"))
    pdf(out_pdf, width = 6, height = 5)
    for (pred in c(env_vars, plant_vars, fungal_vars))
      draw_scatter(pred$var, resp$var, pred$lab, resp$lab, sub$data)
    dev.off()
    message("Wrote: ", file.path(sub$name, basename(out_pdf)))
  }

  write_summary_csv(sub$data, sub_dir)

  for (resp in response_vars)
    write_master_figure(resp$var, resp$lab, sub$data, sub$name, sub_dir)
}

cat("\nDone. Output in:", OUT_DIR, "\n")
