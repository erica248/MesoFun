# Table 17: Model comparison across 10 CAZy response variables.
# For each response, fits three OLS models and selects best by 2-AIC rule.
# Outputs to figures/17/with_ash/ and figures/17/without_ash/

suppressMessages({
  library(dplyr)
  library(stringr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

all_cazy_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

RESPONSE_DEFS <- list(
  list(name = "Total CAZy",     origin = NULL,                substrate = NULL,            section = "Total"),
  list(name = "Plant Biomass",  origin = "Plant Biomass",     substrate = NULL,            section = "Origin"),
  list(name = "Fungal Biomass", origin = "Fungal Biomass",    substrate = NULL,            section = "Origin"),
  list(name = "Bacterial Bio.", origin = "Bacterial Biomass", substrate = NULL,            section = "Origin"),
  list(name = "Cellulose",      origin = "Plant Biomass",     substrate = "Cellulose",     section = "Substrate"),
  list(name = "Hemicellulose",  origin = "Plant Biomass",     substrate = "Hemicellulose", section = "Substrate"),
  list(name = "Lignin",         origin = "Plant Biomass",     substrate = "Lignin",        section = "Substrate"),
  list(name = "Chitin",         origin = "Fungal Biomass",    substrate = "Chitin",        section = "Substrate"),
  list(name = "Glucans",        origin = "Fungal Biomass",    substrate = "Glucans",       section = "Substrate"),
  list(name = "Peptidoglycan",  origin = "Bacterial Biomass", substrate = "Peptidoglycan", section = "Substrate")
)

agg_pgc <- function(data, filter_origin = NULL, filter_substrate = NULL) {
  d <- data
  if (!is.null(filter_origin))    d <- d[d$origin    == filter_origin,    ]
  if (!is.null(filter_substrate)) d <- d[d$substrate == filter_substrate, ]
  d <- unique(d[, c("sample", "family", "stand_type", "count", "orthodb_geo_mean")])
  d %>%
    group_by(sample, stand_type) %>%
    summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop")
}

std_betas_ci <- function(m) {
  mm     <- model.matrix(m)
  y_sd   <- sd(m$model[[1]])
  coefs  <- coef(m)[-1]
  ci_raw <- confint(m)[-1, , drop = FALSE]
  setNames(
    lapply(names(coefs), function(nm) {
      if (nm %in% colnames(mm)) {
        s <- sd(mm[, nm]) / y_sd
        c(est = coefs[[nm]] * s,
          lo  = ci_raw[nm, 1] * s,
          hi  = ci_raw[nm, 2] * s)
      } else {
        c(est = NA_real_, lo = NA_real_, hi = NA_real_)
      }
    }),
    names(coefs)
  )
}

.get_b <- function(bc, nm) {
  if (nm %in% names(bc)) bc[[nm]] else c(est = NA_real_, lo = NA_real_, hi = NA_real_)
}

best_by_2aic <- function(aic1, aic2, aic3) {
  best_aic <- min(aic1, aic2, aic3)
  if (aic1 - best_aic <= 2) return("M1")
  if (aic2 - best_aic <= 2) return("M2")
  return("M3")
}

fit_models <- function(pgc_df, env_df, stand_order) {
  d <- pgc_df %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(env_df, by = "stake")
  ok <- is.finite(d$pgc) & is.finite(d$pH) & is.finite(d$CN_ratio) & is.finite(d$vwc)
  d  <- d[ok, ]
  if (nrow(d) < 10) return(NULL)
  d$stand_type <- factor(d$stand_type, levels = stand_order)

  m1 <- lm(pgc ~ pH + CN_ratio + vwc,                                        data = d)
  m2 <- lm(pgc ~ pH + CN_ratio + vwc + stand_type,                           data = d)
  m3 <- lm(pgc ~ pH * stand_type + CN_ratio * stand_type + vwc * stand_type, data = d)

  s1   <- summary(m1)
  aic1 <- AIC(m1); aic2 <- AIC(m2); aic3 <- AIC(m3)
  best <- best_by_2aic(aic1, aic2, aic3)
  best_m <- switch(best, M1 = m1, M2 = m2, M3 = m3)

  beta_src <- best_m
  if (best == "M3") {
    dc <- d
    dc$pH       <- d$pH       - mean(d$pH)
    dc$CN_ratio <- d$CN_ratio - mean(d$CN_ratio)
    dc$vwc      <- d$vwc      - mean(d$vwc)
    beta_src <- lm(pgc ~ pH * stand_type + CN_ratio * stand_type + vwc * stand_type, data = dc)
  }
  bc         <- std_betas_ci(beta_src)
  b_pH    <- .get_b(bc, "pH");             b_CN  <- .get_b(bc, "CN_ratio")
  b_vwc   <- .get_b(bc, "vwc")
  b_oak   <- .get_b(bc, "stand_typeoak");  b_mix <- .get_b(bc, "stand_typemixed")
  hci <- function(b) if (all(is.na(b))) NA_real_ else (b["hi"] - b["lo"]) / 2

  list(
    n          = nrow(d),
    M1_R2      = s1$r.squared,
    M2_R2      = summary(m2)$r.squared,
    M3_R2      = summary(m3)$r.squared,
    pH_p       = coef(s1)[["pH",       "Pr(>|t|)"]],
    CN_p       = coef(s1)[["CN_ratio", "Pr(>|t|)"]],
    vwc_p      = coef(s1)[["vwc",      "Pr(>|t|)"]],
    M2_stand_p = tryCatch(anova(m1, m2)[["Pr(>F)"]][2], error = function(e) NA_real_),
    M3_int_p   = tryCatch(anova(m2, m3)[["Pr(>F)"]][2], error = function(e) NA_real_),
    AIC_M1     = aic1, AIC_M2 = aic2, AIC_M3 = aic3,
    best_2aic  = best,
    beta_pH    = b_pH["est"],   beta_pH_hci    = hci(b_pH),
    beta_CN    = b_CN["est"],   beta_CN_hci    = hci(b_CN),
    beta_vwc   = b_vwc["est"],  beta_vwc_hci   = hci(b_vwc),
    beta_oak   = b_oak["est"],  beta_oak_hci   = hci(b_oak),
    beta_mixed = b_mix["est"],  beta_mixed_hci = hci(b_mix)
  )
}

fmt_p    <- function(p) if (is.na(p))  "—" else if (p < 0.001) "<0.001" else sprintf("%.4f", p)
fmt_r2   <- function(r) if (is.na(r))  "—" else sprintf("%.3f", r)
fmt_aic  <- function(a) if (is.na(a))  "—" else sprintf("%.1f", a)
fmt_beta <- function(b) if (is.na(b))  "—" else sprintf("%+.2f", b)

COL_DEFS <- list(
  list(id="Response",   label="Response",    group=NA,             width=2.38, is_pval=FALSE, fmt=as.character),
  list(id="n",          label="n",           group=NA,             width=0.42, is_pval=FALSE, fmt=as.character),
  list(id="M1_R2",      label="M1",          group="R²",      width=0.85, is_pval=FALSE, fmt=fmt_r2),
  list(id="M2_R2",      label="M2",          group="R²",      width=0.85, is_pval=FALSE, fmt=fmt_r2),
  list(id="M3_R2",      label="M3",          group="R²",      width=0.85, is_pval=FALSE, fmt=fmt_r2),
  list(id="pH_p",       label="pH\n(M1)",    group="p-values",     width=0.98, is_pval=TRUE,  fmt=fmt_p),
  list(id="CN_p",       label="C:N\n(M1)",   group="p-values",     width=0.98, is_pval=TRUE,  fmt=fmt_p),
  list(id="vwc_p",      label="VWC\n(M1)",   group="p-values",     width=0.98, is_pval=TRUE,  fmt=fmt_p),
  list(id="M2_stand_p", label="stand\n(M2)", group="p-values",     width=1.05, is_pval=TRUE,  fmt=fmt_p),
  list(id="M3_int_p",   label="int\n(M3)",   group="p-values",     width=1.05, is_pval=TRUE,  fmt=fmt_p),
  list(id="AIC_M1",     label="M1",          group="AIC",          width=1.18, is_pval=FALSE, fmt=fmt_aic),
  list(id="AIC_M2",     label="M2",          group="AIC",          width=1.18, is_pval=FALSE, fmt=fmt_aic),
  list(id="AIC_M3",     label="M3",          group="AIC",          width=1.18, is_pval=FALSE, fmt=fmt_aic),
  list(id="beta_pH",    label="pH",          group="Std. β ± 95% CI", width=1.40, is_pval=FALSE, fmt=fmt_beta, ci_col="beta_pH_hci"),
  list(id="beta_CN",    label="C:N",         group="Std. β ± 95% CI", width=1.40, is_pval=FALSE, fmt=fmt_beta, ci_col="beta_CN_hci"),
  list(id="beta_vwc",   label="VWC",         group="Std. β ± 95% CI", width=1.40, is_pval=FALSE, fmt=fmt_beta, ci_col="beta_vwc_hci"),
  list(id="beta_oak",   label="oak\nvs pine",group="Std. β ± 95% CI", width=1.48, is_pval=FALSE, fmt=fmt_beta, ci_col="beta_oak_hci"),
  list(id="beta_mixed", label="mix\nvs pine",group="Std. β ± 95% CI", width=1.48, is_pval=FALSE, fmt=fmt_beta, ci_col="beta_mixed_hci")
)

nc      <- length(COL_DEFS)
cwid    <- sapply(COL_DEFS, `[[`, "width")
total_w <- sum(cwid)
xcum    <- c(0, cumsum(cwid))
xc      <- xcum[-1] - cwid / 2

aic_j  <- which(sapply(COL_DEFS, function(cd) identical(cd$group, "AIC")))
beta_j <- which(sapply(COL_DEFS, function(cd) grepl("Std", cd$group %||% "")))

GH <- 0.75; CH <- 0.92; SH <- 0.62; DH <- 1.00

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash or elm")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "17", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  stake_env <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
    filter(metagenomics == "yes") %>%
    select(stake, pH, CN_ratio, vwc = `vwc_2026-06-15`)

  results_list <- lapply(RESPONSE_DEFS, function(rd) {
    pgc_df <- agg_pgc(cazy_long_v2, filter_origin = rd$origin, filter_substrate = rd$substrate)
    res    <- fit_models(pgc_df, stake_env, stand_order)
    if (is.null(res)) { cat("Skipped (n<10):", rd$name, "\n"); return(NULL) }
    cat(sprintf("%-20s best=%-2s  R²=%.3f  pH β=%+.2f  oak β=%s  mix β=%s\n",
                rd$name, res$best_2aic, res$M1_R2,
                ifelse(is.na(res$beta_pH), 0, res$beta_pH),
                ifelse(is.na(res$beta_oak),   "—", sprintf("%+.2f", res$beta_oak)),
                ifelse(is.na(res$beta_mixed), "—", sprintf("%+.2f", res$beta_mixed))))
    data.frame(
      Response   = rd$name,  section = rd$section,
      n          = res$n,
      M1_R2      = res$M1_R2,      M2_R2 = res$M2_R2,    M3_R2 = res$M3_R2,
      pH_p       = res$pH_p,       CN_p  = res$CN_p,     vwc_p = res$vwc_p,
      M2_stand_p = res$M2_stand_p, M3_int_p = res$M3_int_p,
      AIC_M1     = res$AIC_M1,     AIC_M2 = res$AIC_M2,  AIC_M3 = res$AIC_M3,
      best_2aic      = res$best_2aic,
      beta_pH        = res$beta_pH,        beta_pH_hci    = res$beta_pH_hci,
      beta_CN        = res$beta_CN,        beta_CN_hci    = res$beta_CN_hci,
      beta_vwc       = res$beta_vwc,       beta_vwc_hci   = res$beta_vwc_hci,
      beta_oak       = res$beta_oak,       beta_oak_hci   = res$beta_oak_hci,
      beta_mixed     = res$beta_mixed,     beta_mixed_hci = res$beta_mixed_hci,
      stringsAsFactors = FALSE
    )
  })
  results_df <- do.call(rbind, Filter(Negate(is.null), results_list))

  write.csv(results_df[, !names(results_df) %in% "section"],
            file.path(out_dir, "17_model_comparison_table.csv"), row.names = FALSE)
  cat("CSV saved to", file.path(out_dir, "17_model_comparison_table.csv"), "\n")

  SECTIONS <- list(
    list(label = "Total",     rows = which(results_df$section == "Total")),
    list(label = "Origin",    rows = which(results_df$section == "Origin")),
    list(label = "Substrate", rows = which(results_df$section == "Substrate"))
  )

  n_data <- nrow(results_df)
  n_sec  <- length(SECTIONS)
  y_max  <- GH + CH + n_sec * SH + n_data * DH

  open_png(file.path(out_dir, "17_model_comparison_table.png"),
           width_px  = 2650,
           height_px = max(900, round((y_max + 0.8) * 105)),
           res       = plot_resolution)

  par(mar = c(2.2, 0.4, 2.8, 0.4))
  plot(NA,
       xlim = c(0, total_w), ylim = c(0, y_max),
       axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")

  mtext("CAZy abundance model comparison: pgc ~ pH + C:N ± stand type  (n = 30)",
        side = 3, line = 1.4, cex = 0.74, font = 2)
  mtext("M1: pgc ~ pH + C:N  |  M2: M1 + stand_type  |  M3: M1 × stand_type  |  Best model: 2-AIC rule (prefer simpler if ΔAIC ≤ 2)  |  β from best model",
        side = 3, line = 0.15, cex = 0.51, col = "gray40")

  y <- y_max

  y_top <- y; y_bot <- y - GH
  rect(0, y_bot, total_w, y_top, col = "gray72", border = NA)

  groups <- sapply(COL_DEFS, function(cd) if (is.null(cd$group) || is.na(cd$group)) "" else cd$group)
  rl     <- rle(groups)
  j_cur  <- 1L
  for (k in seq_along(rl$values)) {
    g   <- rl$values[k]
    len <- rl$lengths[k]
    j_end <- j_cur + len - 1L
    if (nzchar(g)) {
      gx0 <- xcum[j_cur]; gx1 <- xcum[j_end + 1L]
      bg_col <- switch(g,
        "R²"                     = "#d4e6f1",
        "p-values"               = "#fde8d8",
        "AIC"                    = "#d5f5e3",
        "Std. β (best model)"    = "#e8daef",
        "gray83"
      )
      rect(gx0 + 0.03, y_bot + 0.05, gx1 - 0.03, y_top - 0.05,
           col = bg_col, border = "gray55", lwd = 0.7)
      text((gx0 + gx1) / 2, (y_bot + y_top) / 2, g,
           font = 2, cex = 0.64, adj = c(0.5, 0.5))
    }
    j_cur <- j_end + 1L
  }
  y <- y_bot

  y_top <- y; y_bot <- y - CH
  rect(0, y_bot, total_w, y_top, col = "gray85", border = NA)
  for (j in seq_len(nc)) {
    text(xc[j], (y_top + y_bot) / 2, COL_DEFS[[j]]$label,
         font = 2, cex = 0.55, adj = c(0.5, 0.5))
  }
  segments(0, y_top, total_w, y_top, col = "gray45", lwd = 0.9)
  segments(0, y_bot, total_w, y_bot, col = "gray45", lwd = 1.2)
  y <- y_bot

  data_row_counter <- 0L
  for (sec_i in seq_along(SECTIONS)) {
    sec <- SECTIONS[[sec_i]]

    if (sec_i > 1) segments(0, y, total_w, y, col = "gray28", lwd = 2.2)

    y_top <- y; y_bot <- y - SH
    rect(0, y_bot, total_w, y_top, col = "gray87", border = NA)
    text(0.10, (y_top + y_bot) / 2, sec$label,
         font = 2, cex = 0.64, adj = c(0, 0.5), col = "gray18")
    y <- y_bot

    for (ri in sec$rows) {
      data_row_counter <- data_row_counter + 1L
      y_top <- y; y_bot <- y - DH
      bg <- if (data_row_counter %% 2L == 1L) "white" else "gray97"
      rect(0, y_bot, total_w, y_top, col = bg, border = NA)

      best_mod   <- results_df[["best_2aic"]][ri]
      best_aic_j <- switch(best_mod, M1 = aic_j[1], M2 = aic_j[2], M3 = aic_j[3], NA_integer_)

      for (j in seq_len(nc)) {
        cd  <- COL_DEFS[[j]]
        raw <- results_df[[cd$id]][ri]
        if (!is.null(cd$ci_col)) {
          hci_val <- results_df[[cd$ci_col]][ri]
          val <- if (is.na(raw) || is.na(hci_val)) "—" else
                 sprintf("%+.2f ± %.2f", raw, hci_val)
        } else {
          val <- cd$fmt(raw)
        }

        is_sig      <- isTRUE(cd$is_pval) && is.numeric(raw) && !is.na(raw) && raw < 0.05
        is_best_aic <- !is.na(best_aic_j) && j == best_aic_j
        is_beta_col <- grepl("beta_", cd$id)
        is_pos_beta <- is_beta_col && is.numeric(raw) && !is.na(raw) && raw > 0
        is_neg_beta <- is_beta_col && is.numeric(raw) && !is.na(raw) && raw < 0

        if (is_best_aic) {
          rect(xcum[j] + 0.03, y_bot + 0.06, xcum[j + 1] - 0.03, y_top - 0.06,
               col = adjustcolor("seagreen3", alpha.f = 0.22), border = NA)
        }

        txt_col  <- if      (is_sig)      "firebrick3"
                    else if (is_pos_beta) "steelblue4"
                    else if (is_neg_beta) "firebrick4"
                    else                  "gray15"
        txt_font <- if (is_sig || is_best_aic) 2L else 1L

        text(xc[j], (y_top + y_bot) / 2, val,
             col  = txt_col, font = txt_font,
             cex  = 0.60, adj = c(0.5, 0.5), xpd = NA)
      }

      segments(0, y_bot, total_w, y_bot, col = "gray86", lwd = 0.4)
      y <- y_bot
    }
  }

  for (j in seq_len(nc - 1)) {
    g_cur  <- groups[j]; g_next <- groups[j + 1]
    is_boundary <- (g_cur != g_next) || (nzchar(g_cur) && !nzchar(g_next)) || (!nzchar(g_cur) && nzchar(g_next))
    segments(xcum[j + 1], 0, xcum[j + 1], y_max,
             col = if (is_boundary) "gray50" else "gray83",
             lwd = if (is_boundary) 1.0      else 0.4)
  }

  rect(0, 0, total_w, y_max, col = NA, border = "gray28", lwd = 1.3)

  mtext(paste0("Red bold p < 0.05  |  Green shaded AIC = best model (global 2-AIC rule: simplest model within 2 AIC of global best)  |",
               "  β: blue = positive, red = negative  |  oak/mix β relative to pine  |  M3 β at mean pH/C:N/VWC"),
        side = 1, line = 0.7, cex = 0.48, col = "gray38", adj = 0, xpd = NA)

  dev.off()
  cat("Table PNG saved to", file.path(out_dir, "17_model_comparison_table.png"), "\n")
}
