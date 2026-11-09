# Spatial checks on Table 17. The M3 fits and the main table are unchanged; this script reports
# whether space alters them.
#   Moran's I: responses, predictors, and M3 residuals, under inverse-distance and <=50 m weights.
#              Residual p-values use a Monte Carlo null (iid errors passed through the M3 design),
#              because residuals from a fitted model are not independent even when errors are.
#   Power:     how often Moran's I detects exponentially correlated errors in this layout, and the
#              OLS false-positive rate for am_ba under those errors.
#   Sensitivity of M3 coefficients: exponential GLS (range estimated, and range assumed), x + y
#              trend surface, and spatial-cluster fixed effects (within-cluster effects only).
#   Model selection: M1/M2/M3 by the Table 17 dAIC < 2 rule, under OLS and exponential GLS.
# All Table 17 responses are currently Gaussian, which GLS requires; any that are not get flagged.
# Checks on the Figure 3a models themselves. Outputs to figures/SupplementalTableX_CazymeSpatialStats/
# as Fig3aModels_*

suppressMessages({
  library(dplyr)
  library(stringr)
  library(nlme)
  library(ape)
  library(knitr)
  library(kableExtra)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_spatial.R")

SPATIAL_SEED      <- 17
N_NULL_SIMS       <- 9999
N_POWER_SIMS      <- 5000
NEIGHBOR_DIST     <- 50                  # metres, for the binary Moran weights
ASSUMED_RANGES    <- c(20, 40, 60, 100)  # metres, for fixed-range GLS and the power simulation
GLS_RANGE_STARTS  <- c(10, 40, 100, 200) # the likelihood can be flat, so fit from several starts

FORMULA_M1 <- pgc ~ pH + CN_ratio
FORMULA_M2 <- pgc ~ pH + CN_ratio + its_copies + its_richness + sap_pct
FORMULA_M3 <- pgc ~ pH + CN_ratio + its_copies + its_richness + sap_pct + am_ba
PREDICTORS <- c("pH", "CN_ratio", "its_copies", "its_richness", "sap_pct", "am_ba")

RESPONSE_DEFS <- list(
  list(name = "Total CAZy",     origin = NULL,                substrate = NULL,            section = "Total"),
  list(name = "Plant Biomass",  origin = "Plant Biomass",     substrate = NULL,            section = "Origin"),
  list(name = "Fungal Biomass", origin = "Fungal Biomass",    substrate = NULL,            section = "Origin"),
  list(name = "Bacterial Biomass", origin = "Bacterial Biomass", substrate = NULL,            section = "Origin"),
  list(name = "Cellulose",      origin = "Plant Biomass",     substrate = "Cellulose",     section = "Substrate"),
  list(name = "Hemicellulose",  origin = "Plant Biomass",     substrate = "Hemicellulose", section = "Substrate"),
  list(name = "Lignin",         origin = "Plant Biomass",     substrate = "Lignin",        section = "Substrate"),
  list(name = "Chitin",         origin = "Fungal Biomass",    substrate = "Chitin",        section = "Substrate"),
  list(name = "Glucans",        origin = "Fungal Biomass",    substrate = "Glucans",       section = "Substrate"),
  list(name = "Peptidoglycan",  origin = "Bacterial Biomass", substrate = "Peptidoglycan", section = "Substrate")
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

best_by_2aic <- function(aic1, aic2, aic3) {
  if (any(is.na(c(aic1, aic2, aic3)))) return(NA_character_)
  best_aic <- min(aic1, aic2, aic3)
  if (aic1 - best_aic < 2) return("M1")
  if (aic2 - best_aic < 2) return("M2")
  return("M3")
}

# --- Data: same stakes, predictors, and ITS scaling as Table 17 ---
its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)

sap_pct_df <- read.csv(PATH_ITS_CLEAN, check.names = FALSE) %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = TRUE),
    sap_reads   = sum(read_count[grepl("saprotroph", primary_lifestyle, ignore.case = TRUE)],
                      na.rm = TRUE),
    sap_pct     = sap_reads / total_reads,
    .groups     = "drop"
  ) %>%
  select(stake, sap_pct)

stake_raw_env <- read_stake_data() %>%
  filter(metagenomics == "yes")
stake_raw_env$am_ba <- stake_raw_env$AM_basal_area_cm2_per_m2
stake_env <- stake_raw_env %>%
  select(stake, x, y, pH, CN_ratio, its_richness = ITS_OTU_richness, am_ba) %>%
  left_join(its_qpcr,   by = "stake") %>%
  left_join(sap_pct_df, by = "stake")

cazy_long_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS) %>%
  filter(stand_type %in% STAND_ORDER)

build_model_data <- function(rd) {
  d <- agg_pgc(cazy_long_v2, filter_origin = rd$origin, filter_substrate = rd$substrate) %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(stake_env, by = "stake") %>%
    arrange(stake) %>%
    as.data.frame()
  d <- d[complete.cases(d[, c("pgc", PREDICTORS, "x", "y")]), ]
  d$its_copies   <- d$its_copies   / sd(d$its_copies)
  d$its_richness <- d$its_richness / sd(d$its_richness)
  d$sap_pct      <- d$sap_pct      / sd(d$sap_pct)
  d$block        <- factor(spatial_blocks(d$x, d$y))
  d
}

model_data <- lapply(RESPONSE_DEFS, build_model_data)
names(model_data) <- vapply(RESPONSE_DEFS, `[[`, character(1), "name")
d_ref <- model_data[[1]]
stopifnot(all(vapply(model_data, function(d) identical(d$stake, d_ref$stake), logical(1))))

out_dir <- paper_dir("spatial_stats")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Stakes:", nrow(d_ref), " Spatial clusters:", paste(table(d_ref$block), collapse = ", "), "\n")

# --- Moran's I ---
dist_mat <- as.matrix(dist(d_ref[, c("x", "y")]))
w_invdist <- 1 / dist_mat
diag(w_invdist) <- 0
w_neighbor <- (dist_mat <= NEIGHBOR_DIST) * 1
diag(w_neighbor) <- 0
MORAN_WEIGHTS <- setNames(list(w_invdist, w_neighbor),
                          c("inverse_distance", paste0("within_", NEIGHBOR_DIST, "m")))

# Row-standardized, matching ape::Moran.I; stakes with no neighbors keep a zero row.
row_standardize <- function(w) {
  rs <- rowSums(w)
  rs[rs == 0] <- 1
  w / rs
}
moran_stat <- function(v, w_rs) {
  z <- v - mean(v)
  (length(v) / sum(w_rs)) * sum(z * (w_rs %*% z)) / sum(z^2)
}

X_m3    <- model.matrix(FORMULA_M3, d_ref)
qr_m3   <- qr(X_m3)
n_stake <- nrow(d_ref)

# Null distribution of Moran's I for M3 residuals: depends only on the design and the weights.
set.seed(SPATIAL_SEED)
null_errors <- matrix(rnorm(n_stake * N_NULL_SIMS), nrow = n_stake)
null_resid  <- apply(null_errors, 2, function(e) qr.resid(qr_m3, e))
moran_null  <- lapply(MORAN_WEIGHTS, function(w) {
  w_rs <- row_standardize(w)
  apply(null_resid, 2, moran_stat, w_rs = w_rs)
})

moran_row <- function(variable, type, values, weights_name) {
  m <- Moran.I(values, MORAN_WEIGHTS[[weights_name]])
  is_resid <- type == "M3 residual"
  null <- moran_null[[weights_name]]
  data.frame(
    variable = variable, type = type, weights = weights_name,
    moran_I  = m$observed,
    expected = if (is_resid) mean(null) else m$expected,
    p_analytic = m$p.value,
    p_monte_carlo = if (is_resid) {
      min(1, 2 * min((1 + sum(null <= m$observed)) / (N_NULL_SIMS + 1),
                     (1 + sum(null >= m$observed)) / (N_NULL_SIMS + 1)))
    } else NA_real_,
    stringsAsFactors = FALSE
  )
}

moran_df <- do.call(rbind, lapply(names(MORAN_WEIGHTS), function(wn) {
  rbind(
    do.call(rbind, lapply(PREDICTORS, function(p) moran_row(p, "Predictor", d_ref[[p]], wn))),
    do.call(rbind, lapply(names(model_data), function(n) {
      d <- model_data[[n]]
      rbind(moran_row(n, "Response",    d$pgc,                    wn),
            moran_row(n, "M3 residual", residuals(lm(FORMULA_M3, d)), wn))
    }))
  )
}))
write.csv(moran_df, file.path(out_dir, "Fig3aModels_MoransI_residuals.csv"), row.names = FALSE)
cat("CSV saved to", file.path(out_dir, "Fig3aModels_MoransI_residuals.csv"), "\n")

# --- Power of Moran's I, and OLS false positives for am_ba, under exponential errors ---
XtX_inv   <- chol2inv(qr.R(qr_m3))
am_ba_idx <- which(colnames(X_m3) == "am_ba")
ols_df    <- n_stake - ncol(X_m3)

set.seed(SPATIAL_SEED + 1)
power_df <- do.call(rbind, lapply(ASSUMED_RANGES, function(rng) {
  L <- t(chol(exp(-dist_mat / rng)))
  errors <- L %*% matrix(rnorm(n_stake * N_POWER_SIMS), nrow = n_stake)
  resid  <- apply(errors, 2, function(e) qr.resid(qr_m3, e))
  t_am_ba <- qr.coef(qr_m3, errors)[am_ba_idx, ] /
    sqrt(colSums(resid^2) / ols_df * XtX_inv[am_ba_idx, am_ba_idx])
  do.call(rbind, lapply(names(MORAN_WEIGHTS), function(wn) {
    w_rs <- row_standardize(MORAN_WEIGHTS[[wn]])
    crit <- quantile(moran_null[[wn]], c(0.025, 0.975))
    obs  <- apply(resid, 2, moran_stat, w_rs = w_rs)
    data.frame(
      assumed_range_m      = rng,
      correlation_at_20m   = exp(-20 / rng),
      weights              = wn,
      moran_power          = mean(obs < crit[1] | obs > crit[2]),
      ols_am_ba_false_pos  = mean(abs(t_am_ba) > qt(0.975, ols_df)),
      stringsAsFactors     = FALSE
    )
  }))
}))
write.csv(power_df, file.path(out_dir, "Fig3aModels_MoransI_power.csv"), row.names = FALSE)
cat("CSV saved to", file.path(out_dir, "Fig3aModels_MoransI_power.csv"), "\n")

# --- GLS helpers ---
# Fit an exponential GLS with a free range from each start and keep the best likelihood.
fit_gls_free <- function(f, d, method) {
  fits <- lapply(GLS_RANGE_STARTS, function(rng) {
    tryCatch(gls(f, data = d, method = method,
                 correlation = corExp(value = rng, form = ~ x + y)),
             error = function(e) NULL)
  })
  fits <- Filter(Negate(is.null), fits)
  if (length(fits) == 0) return(NULL)
  fits[[which.max(vapply(fits, function(m) as.numeric(logLik(m)), numeric(1)))]]
}

gls_range <- function(m) {
  if (is.null(m)) return(NA_real_)
  as.numeric(coef(m$modelStruct$corStruct, unconstrained = FALSE))
}

coef_table <- function(m) {
  if (inherits(m, "gls")) {
    tt <- summary(m)$tTable
    tt[, c("Value", "Std.Error", "p-value"), drop = FALSE]
  } else {
    coef(summary(m))[, c("Estimate", "Std. Error", "Pr(>|t|)"), drop = FALSE]
  }
}

# Standardized beta + Wald 95% half-width, on the same scale as Table 17 (Gaussian: sd(x) / sd(y)).
term_rows <- function(m, d, response, approach) {
  if (is.null(m)) return(NULL)
  ct    <- coef_table(m)
  terms <- intersect(rownames(ct), c(PREDICTORS, "x", "y"))
  do.call(rbind, lapply(terms, function(tm) {
    s <- sd(d[[tm]]) / sd(d$pgc)
    data.frame(
      Response = response, approach = approach, term = tm,
      beta_std = ct[tm, 1] * s,
      beta_hci = 1.96 * ct[tm, 2] * s,
      p        = ct[tm, 3],
      stringsAsFactors = FALSE
    )
  }))
}

# --- Fit every approach for every response ---
range_label <- function(rng) sprintf("GLS range %d m", rng)

fit_results <- lapply(RESPONSE_DEFS, function(rd) {
  d <- model_data[[rd$name]]

  # Same rule Table 17 uses to choose a family.
  m0   <- lm(FORMULA_M1, d)
  sw_p <- shapiro.test(residuals(m0))$p.value
  tw   <- mean(d$pgc == 0) > 0.15 || sw_p < 0.05
  if (tw) cat("  [", rd$name, "is Tweedie in Table 17; Gaussian results here are approximate ]\n")

  ols <- list(lm(FORMULA_M1, d), lm(FORMULA_M2, d), lm(FORMULA_M3, d))
  # ML for comparing fixed effects by AIC; REML for reported coefficients.
  gls_ml <- lapply(list(FORMULA_M1, FORMULA_M2, FORMULA_M3), fit_gls_free, d = d, method = "ML")
  gls_reml <- fit_gls_free(FORMULA_M3, d, "REML")

  aic_ols <- vapply(ols, AIC, numeric(1))
  aic_gls <- vapply(gls_ml, function(m) if (is.null(m)) NA_real_ else AIC(m), numeric(1))
  lr_stat <- if (is.null(gls_ml[[3]])) NA_real_ else
    max(0, 2 * (as.numeric(logLik(gls_ml[[3]])) - as.numeric(logLik(ols[[3]]))))

  fixed_range <- lapply(ASSUMED_RANGES, function(rng) {
    gls(FORMULA_M3, data = d, method = "REML",
        correlation = corExp(value = rng, form = ~ x + y, fixed = TRUE))
  })

  terms <- rbind(
    term_rows(ols[[3]], d, rd$name, "OLS (Table 17)"),
    term_rows(gls_reml, d, rd$name, "GLS range estimated"),
    do.call(rbind, Map(function(m, rng) term_rows(m, d, rd$name, range_label(rng)),
                       fixed_range, ASSUMED_RANGES)),
    term_rows(lm(update(FORMULA_M3, . ~ . + x + y), d),  d, rd$name, "x + y trend"),
    term_rows(lm(update(FORMULA_M3, . ~ . + block), d),  d, rd$name, "Cluster fixed effects")
  )

  selection <- data.frame(
    Response  = rd$name, section = rd$section, n = nrow(d),
    family_table17 = if (tw) "Tweedie" else "Gaussian",
    AIC_M1_OLS = aic_ols[1], AIC_M2_OLS = aic_ols[2], AIC_M3_OLS = aic_ols[3],
    best_OLS   = best_by_2aic(aic_ols[1], aic_ols[2], aic_ols[3]),
    AIC_M1_GLS = aic_gls[1], AIC_M2_GLS = aic_gls[2], AIC_M3_GLS = aic_gls[3],
    best_GLS   = best_by_2aic(aic_gls[1], aic_gls[2], aic_gls[3]),
    range_M3_ML_m    = gls_range(gls_ml[[3]]),
    range_M3_REML_m  = gls_range(gls_reml),
    LRT_M3_vs_OLS    = lr_stat,
    # Range sits on the boundary at 0, so the null is a 50:50 mix of chi-square(1) and a point mass at 0.
    LRT_M3_p         = if (is.na(lr_stat)) NA_real_ else if (lr_stat < 1e-6) 1 else
      0.5 * pchisq(lr_stat, 1, lower.tail = FALSE),
    stringsAsFactors = FALSE, row.names = NULL
  )
  list(terms = terms, selection = selection)
})

terms_df     <- do.call(rbind, lapply(fit_results, `[[`, "terms"))
selection_df <- do.call(rbind, lapply(fit_results, `[[`, "selection"))
rownames(terms_df) <- NULL

write.csv(terms_df, file.path(out_dir, "Fig3aModels_spatial_sensitivity_all_terms.csv"), row.names = FALSE)
cat("CSV saved to", file.path(out_dir, "Fig3aModels_spatial_sensitivity_all_terms.csv"), "\n")
write.csv(selection_df[, names(selection_df) != "section"],
          file.path(out_dir, "Fig3aModels_GLS_model_selection.csv"), row.names = FALSE)
cat("CSV saved to", file.path(out_dir, "Fig3aModels_GLS_model_selection.csv"), "\n")

# === kable visualization ===

heavy_css <- "-webkit-text-stroke: 0.45px currentColor;"

approaches <- c("OLS (Table 17)", "GLS range estimated", range_label(ASSUMED_RANGES),
                "x + y trend", "Cluster fixed effects")

am_ba_cell <- function(response, approach) {
  r <- terms_df[terms_df$Response == response & terms_df$approach == approach & terms_df$term == "am_ba", ]
  if (nrow(r) != 1) return("—")
  sig <- r$p < 0.05
  cell_spec(sprintf("%+.2f±%.2f", r$beta_std, r$beta_hci), bold = sig,
            color = if (r$beta_std > 0) "#7b241c" else "#1a5276", format = "html",
            extra_css = if (sig) heavy_css else NULL)
}

moran_cell <- function(response, weights_name) {
  r <- moran_df[moran_df$variable == response & moran_df$type == "M3 residual" &
                  moran_df$weights == weights_name, ]
  sprintf("%+.2f (%.2f)", r$moran_I, r$p_monte_carlo)
}

disp <- data.frame(
  Response = selection_df$Response,
  moran_inv = vapply(selection_df$Response, moran_cell, character(1), weights_name = names(MORAN_WEIGHTS)[1]),
  moran_nb  = vapply(selection_df$Response, moran_cell, character(1), weights_name = names(MORAN_WEIGHTS)[2]),
  # Ranges far below the 20 m stake spacing are all equivalent to independence; their values mean nothing.
  range_m   = ifelse(selection_df$range_M3_REML_m < 5, "≈0", sprintf("%.0f", selection_df$range_M3_REML_m)),
  best_OLS  = selection_df$best_OLS,
  best_GLS  = selection_df$best_GLS,
  stringsAsFactors = FALSE, row.names = NULL
)
for (a in approaches) {
  disp[[a]] <- vapply(selection_df$Response, am_ba_cell, character(1), approach = a)
}

col_names_html <- c(
  "Response",
  "Inverse<br>distance", paste0("Within<br>", NEIGHBOR_DIST, " m"),
  "Estimated<br>range (m)",
  "OLS", "GLS",
  "OLS<br><i style='font-weight:normal'>(Table 17)</i>",
  "GLS<br><i style='font-weight:normal'>range estimated</i>",
  paste0("GLS<br><i style='font-weight:normal'>range ", ASSUMED_RANGES, " m</i>"),
  "x + y<br>trend",
  "Cluster fixed<br>effects"
)

sec_rows <- list(
  Total     = range(which(selection_df$section == "Total")),
  Origin    = range(which(selection_df$section == "Origin")),
  Substrate = range(which(selection_df$section == "Substrate"))
)

n_approaches <- length(approaches)
first_beta_col <- 7

kt <- kable(disp, format = "html", escape = FALSE,
            col.names = col_names_html,
            align = c("l", rep("c", ncol(disp) - 1))) %>%
  kable_paper(c("hover", "striped"), full_width = TRUE, font_size = 11,
              html_font = "Arial") %>%
  add_header_above(
    setNames(c(1, 2, 1, 2, n_approaches),
             c(" ", "M3 residual Moran's I (p)", "GLS", "Best model", "AM basal area standardized β ± 95% CI (M3)")),
    escape = FALSE, bold = TRUE,
    background = c("white", "#d4e6f1", "#d4e6f1", "#d5f5e3", "#e8daef")
  ) %>%
  pack_rows("Total",     sec_rows$Total[1],     sec_rows$Total[2],     bold = TRUE) %>%
  pack_rows("Origin",    sec_rows$Origin[1],    sec_rows$Origin[2],    bold = TRUE) %>%
  pack_rows("Substrate", sec_rows$Substrate[1], sec_rows$Substrate[2], bold = TRUE) %>%
  column_spec(1, bold = TRUE, width = "9em") %>%
  column_spec(2, border_left = "2px solid #777") %>%
  column_spec(5, border_left = "2px solid #777") %>%
  column_spec(first_beta_col, border_left = "2px solid #777") %>%
  footnote(general = paste0(
    "Bold: p < 0.05. Moran's I p-values are Monte Carlo, from iid errors passed through the M3 design. ",
    "Fixed-range GLS assumes the stated range with no nugget. Spatial clusters link stakes within 30 m. ",
    "Best model: Table 17 ΔAIC < 2 rule."
  ), general_title = "", escape = FALSE)

lightable_css <- paste(readLines(
  system.file("lightable-0.0.1/lightable.css", package = "kableExtra"), warn = FALSE
), collapse = "\n")

html_str <- paste0(
  '<!DOCTYPE html><html><head><meta charset="UTF-8">',
  '<style>', lightable_css, '</style>',
  '<style>',
  'body { display: inline-block; padding: 20px; background: white; }',
  'table { border-collapse: collapse; }',
  'th, td { white-space: nowrap; }',
  '</style>',
  '</head><body>',
  as.character(kt),
  '</body></html>'
)

html_path <- file.path(out_dir, "Fig3aModels_spatial_sensitivity_table.html")
writeLines(html_str, html_path, useBytes = TRUE)
cat("HTML saved to", html_path, "\n")

png_path <- file.path(out_dir, "Fig3aModels_spatial_sensitivity_table.png")
tryCatch(
  webshot2::webshot(
    url      = paste0("file://", normalizePath(html_path, mustWork = TRUE)),
    file     = png_path,
    vwidth   = 3200,
    zoom     = 3,
    delay    = 1,
    selector = "body"
  ),
  error = function(e) cat("PNG export failed:", conditionMessage(e), "\nHTML is at:", html_path, "\n")
)
cat("PNG saved to", png_path, "\n")
