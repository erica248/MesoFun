# Table 17: Model comparison across 10 CAZy response variables.
# M1: abiotic (pH + C:N + VWC)
# M2: abiotic + ITS fungi (ITS_copies + ITS_OTU_richness + saprotrophic relative abundance)
# M3: abiotic + ITS fungi + pine_ba + oak_ba + maple_ba
# Family chosen per response: Gaussian if residuals are normal and <5% zeros,
# else Tweedie GLM via glmmTMB (log link; power p estimated by ML internally).
# Best model selected by 2-AIC rule.
# Outputs to figures/17/with_ash/ and figures/17/without_ash/ as 17_model_comparison_table_speciesBA.*

suppressMessages({
  library(dplyr)
  library(stringr)
  library(glmmTMB)
  library(knitr)
  library(kableExtra)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

all_cazy_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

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

# Standardized betas + Wald 95% CI.
# Gaussian (lm):     β_std = β_raw * sd(x) / sd(y)  — unitless, comparable to r
# Tweedie GLM:  β_std = β_raw * sd(x)           — change in log(μ) per SD of x
#               (dividing by sd(y) is meaningless for a log-link; sd(pgc) is
#               inflated by zeros and lives on a different scale than the coefficients)
std_betas_ci <- function(m) {
  if (inherits(m, "glmmTMB")) {
    cf    <- fixef(m)$cond
    ses   <- sqrt(diag(vcov(m)$cond))
    coefs <- cf[-1];  ses <- ses[-1]
    mm    <- model.matrix(m)
    setNames(lapply(names(coefs), function(nm) {
      if (nm %in% colnames(mm)) {
        s <- sd(mm[, nm])   # x-standardize only; log-link β already on log scale
        c(est = coefs[[nm]] * s,
          lo  = (coefs[[nm]] - 1.96 * ses[[nm]]) * s,
          hi  = (coefs[[nm]] + 1.96 * ses[[nm]]) * s)
      } else c(est = NA_real_, lo = NA_real_, hi = NA_real_)
    }), names(coefs))
  } else {
    mm     <- model.matrix(m)
    y_sd   <- sd(model.frame(m)[[1]])
    coefs  <- coef(m)[-1]
    ci_raw <- confint.default(m)[-1, , drop = FALSE]
    setNames(lapply(names(coefs), function(nm) {
      if (nm %in% colnames(mm)) {
        s <- sd(mm[, nm]) / y_sd
        c(est = coefs[[nm]] * s,
          lo  = ci_raw[nm, 1] * s,
          hi  = ci_raw[nm, 2] * s)
      } else c(est = NA_real_, lo = NA_real_, hi = NA_real_)
    }), names(coefs))
  }
}

.get_b <- function(bc, nm) {
  if (nm %in% names(bc)) bc[[nm]] else c(est = NA_real_, lo = NA_real_, hi = NA_real_)
}

# Extract p-value for a term from model m (handles lm t-test and glmmTMB z-test).
get_coef_p <- function(m, term) {
  if (inherits(m, "glmmTMB")) {
    cc <- summary(m)$coefficients$cond
    if (!term %in% rownames(cc)) return(NA_real_)
    cc[term, "Pr(>|z|)"]
  } else {
    cc <- coef(summary(m))
    if (!term %in% rownames(cc)) return(NA_real_)
    p_col <- intersect(c("Pr(>|t|)", "Pr(>|z|)"), colnames(cc))[1]
    if (is.na(p_col)) return(NA_real_)
    cc[term, p_col]
  }
}

# R²: Gaussian r² for lm; correlation-based pseudo-R² for glmmTMB (cor(fitted, obs)²).
r2_val <- function(m) {
  if (inherits(m, "glmmTMB")) {
    y <- model.frame(m)[[1]]
    cor(fitted(m), y)^2
  } else {
    summary(m)$r.squared
  }
}

# Nested model LRT: F-test for lm, Chi-sq LRT for glmmTMB.
nested_p <- function(m_a, m_b) {
  tryCatch({
    if (inherits(m_a, "glmmTMB")) {
      a     <- anova(m_a, m_b)
      p_col <- grep("Pr", colnames(a), value = TRUE)[1]
      a[[p_col]][2]
    } else {
      anova(m_a, m_b)[["Pr(>F)"]][2]
    }
  }, error = function(e) NA_real_)
}

best_by_2aic <- function(aic1, aic2, aic3) {
  if (any(is.na(c(aic1, aic2, aic3)))) return(NA_character_)
  best_aic <- min(aic1, aic2, aic3)
  if (aic1 - best_aic <= 2) return("M1")
  if (aic2 - best_aic <= 2) return("M2")
  return("M3")
}

fit_models <- function(pgc_df, env_df, stand_order) {
  d <- pgc_df %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(env_df, by = "stake")
  ok <- is.finite(d$pgc) & is.finite(d$pH) & is.finite(d$CN_ratio) &
        is.finite(d$vwc) & is.finite(d$its_copies) & is.finite(d$its_richness) &
        is.finite(d$sap_pct) & is.finite(d$pine_ba) & is.finite(d$oak_ba) & is.finite(d$maple_ba)
  d  <- d[ok, ]
  if (nrow(d) < 10) return(NULL)

  # Scale ITS predictors to unit SD for numerical stability (standardized betas are
  # invariant to this; raw coefficient scale would otherwise span 3+ orders of magnitude).
  d$its_copies   <- d$its_copies   / sd(d$its_copies)
  d$its_richness <- d$its_richness / sd(d$its_richness)
  d$sap_pct       <- d$sap_pct       / sd(d$sap_pct)

  # --- Diagnostics ---
  zero_pct <- mean(d$pgc == 0)
  m0_ols   <- lm(pgc ~ pH + CN_ratio + vwc, data = d)
  sw_p     <- tryCatch(shapiro.test(residuals(m0_ols))$p.value, error = function(e) 1)
  use_tweedie <- zero_pct > 0.15 || sw_p < 0.05

  if (use_tweedie) {
    tw_ok <- tryCatch({
      suppressWarnings({
        m1 <- glmmTMB(pgc ~ pH + CN_ratio + vwc,                                                                    family = tweedie(link = "log"), data = d)
        m2 <- glmmTMB(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness + sap_pct,                             family = tweedie(link = "log"), data = d)
        m3 <- glmmTMB(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness + sap_pct + pine_ba + oak_ba + maple_ba, family = tweedie(link = "log"), data = d)
      })
      all(is.finite(c(AIC(m1), AIC(m2), AIC(m3))))
    }, error = function(e) FALSE)

    if (tw_ok) {
      family_label <- "Tw-GLM"
    } else {
      use_tweedie  <- FALSE
      family_label <- "Gaussian*"
      cat("  [Tweedie fallback to Gaussian]\n")
    }
  }

  if (!use_tweedie) {
    m1 <- lm(pgc ~ pH + CN_ratio + vwc,                                                                    data = d)
    m2 <- lm(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness + sap_pct,                             data = d)
    m3 <- lm(pgc ~ pH + CN_ratio + vwc + its_copies + its_richness + sap_pct + pine_ba + oak_ba + maple_ba, data = d)
    family_label <- if (exists("family_label") && family_label == "Gaussian*") "Gaussian*" else "Gaussian"
  }

  aic1 <- AIC(m1); aic2 <- AIC(m2); aic3 <- AIC(m3)
  best <- best_by_2aic(aic1, aic2, aic3)
  best_m <- if (is.na(best)) m1 else switch(best, M1 = m1, M2 = m2, M3 = m3)

  bc              <- std_betas_ci(m3)
  b_pH            <- .get_b(bc, "pH")
  b_CN            <- .get_b(bc, "CN_ratio")
  b_vwc           <- .get_b(bc, "vwc")
  b_its_copies    <- .get_b(bc, "its_copies")
  b_its_richness  <- .get_b(bc, "its_richness")
  b_sap_pct        <- .get_b(bc, "sap_pct")
  b_pine_ba  <- .get_b(bc, "pine_ba")
  b_oak_ba   <- .get_b(bc, "oak_ba")
  b_maple_ba <- .get_b(bc, "maple_ba")
  hci <- function(b) if (all(is.na(b))) NA_real_ else (b["hi"] - b["lo"]) / 2

  list(
    n                  = nrow(d),
    family             = family_label,
    zero_pct           = zero_pct,
    sw_p               = sw_p,
    best_2aic          = best,
    AIC_M1             = aic1, AIC_M2 = aic2, AIC_M3 = aic3,
    M1_R2              = r2_val(m1),
    M2_R2              = r2_val(m2),
    M3_R2              = r2_val(m3),
    m3_pH_p            = get_coef_p(m3, "pH"),
    m3_CN_p            = get_coef_p(m3, "CN_ratio"),
    m3_vwc_p           = get_coef_p(m3, "vwc"),
    m3_its_copies_p    = get_coef_p(m3, "its_copies"),
    m3_its_richness_p  = get_coef_p(m3, "its_richness"),
    m3_sap_pct_p       = get_coef_p(m3, "sap_pct"),
    m3_pine_ba_p       = get_coef_p(m3, "pine_ba"),
    m3_oak_ba_p        = get_coef_p(m3, "oak_ba"),
    m3_maple_ba_p      = get_coef_p(m3, "maple_ba"),
    beta_pH            = b_pH["est"],           beta_pH_hci           = hci(b_pH),
    beta_CN            = b_CN["est"],           beta_CN_hci           = hci(b_CN),
    beta_vwc           = b_vwc["est"],          beta_vwc_hci          = hci(b_vwc),
    beta_its_copies    = b_its_copies["est"],   beta_its_copies_hci   = hci(b_its_copies),
    beta_its_richness  = b_its_richness["est"], beta_its_richness_hci = hci(b_its_richness),
    beta_sap_pct       = b_sap_pct["est"],      beta_sap_pct_hci      = hci(b_sap_pct),
    beta_pine_ba       = b_pine_ba["est"],      beta_pine_ba_hci      = hci(b_pine_ba),
    beta_oak_ba        = b_oak_ba["est"],       beta_oak_ba_hci       = hci(b_oak_ba),
    beta_maple_ba      = b_maple_ba["est"],     beta_maple_ba_hci     = hci(b_maple_ba)
  )
}

fmt_p    <- function(p) if (is.na(p))  "—" else if (p < 0.001) "<0.001" else sprintf("%.4f", p)
fmt_r2   <- function(r) if (is.na(r))  "—" else sprintf("%.3f", r)
fmt_aic  <- function(a) if (is.na(a))  "—" else sprintf("%.1f", a)
fmt_beta <- function(b) if (is.na(b))  "—" else sprintf("%+.2f", b)
fmt_pct  <- function(p) if (is.na(p))  "—" else sprintf("%.0f%%", p * 100)


its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)

its_clean <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
sap_pct_df <- its_clean %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = TRUE),
    sap_reads   = sum(read_count[grepl("saprotroph", primary_lifestyle, ignore.case = TRUE)],
                      na.rm = TRUE),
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
  out_dir     <- file.path(FIG_DIR, "17", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  stake_raw_env <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
    filter(metagenomics == "yes")
  pine_cols  <- intersect(c("PIST", "PIRE", "PIGL"),         names(stake_raw_env))
  oak_cols   <- intersect(c("QUXX", "QUMA", "QURU"),         names(stake_raw_env))
  maple_cols <- intersect(c("ACSA", "ACRU", "ACSP", "ACXX"), names(stake_raw_env))
  stake_raw_env$pine_ba  <- rowSums(stake_raw_env[, pine_cols,  drop = FALSE], na.rm = TRUE)
  stake_raw_env$oak_ba   <- rowSums(stake_raw_env[, oak_cols,   drop = FALSE], na.rm = TRUE)
  stake_raw_env$maple_ba <- rowSums(stake_raw_env[, maple_cols, drop = FALSE], na.rm = TRUE)
  stake_env <- stake_raw_env %>%
    select(stake, pH, CN_ratio, vwc = `vwc_2026-06-15`, its_richness = ITS_OTU_richness,
           pine_ba, oak_ba, maple_ba) %>%
    left_join(its_qpcr,   by = "stake") %>%
    left_join(sap_pct_df, by = "stake")

  results_list <- lapply(RESPONSE_DEFS, function(rd) {
    pgc_df <- agg_pgc(cazy_long_v2, filter_origin = rd$origin, filter_substrate = rd$substrate)
    res    <- fit_models(pgc_df, stake_env, stand_order)
    if (is.null(res)) { cat("Skipped (n<10):", rd$name, "\n"); return(NULL) }
    cat(sprintf("%-20s [%-6s] zeros=%3.0f%% SW=%.3f  best=%-2s  M3 R²=%.3f  pH β=%+.2f  ITS β=%s\n",
                rd$name, res$family, res$zero_pct * 100, res$sw_p,
                res$best_2aic %||% "—", res$M3_R2,
                ifelse(is.na(res$beta_pH), 0, res$beta_pH),
                ifelse(is.na(res$beta_its_copies), "—", sprintf("%+.2f", res$beta_its_copies))))
    data.frame(
      Response          = rd$name,  section = rd$section,
      n                 = res$n,
      family            = res$family,
      zero_pct          = res$zero_pct,
      sw_p              = res$sw_p,
      best_2aic         = res$best_2aic,
      AIC_M1            = res$AIC_M1,            AIC_M2             = res$AIC_M2,             AIC_M3            = res$AIC_M3,
      M1_R2             = res$M1_R2,             M2_R2              = res$M2_R2,              M3_R2             = res$M3_R2,
      m3_pH_p           = res$m3_pH_p,           m3_CN_p            = res$m3_CN_p,            m3_vwc_p          = res$m3_vwc_p,
      m3_its_copies_p    = res$m3_its_copies_p,    m3_its_richness_p  = res$m3_its_richness_p,
      m3_sap_pct_p      = res$m3_sap_pct_p,
      m3_pine_ba_p      = res$m3_pine_ba_p,      m3_oak_ba_p        = res$m3_oak_ba_p,      m3_maple_ba_p     = res$m3_maple_ba_p,
      beta_pH           = res$beta_pH,           beta_pH_hci           = res$beta_pH_hci,
      beta_CN           = res$beta_CN,           beta_CN_hci           = res$beta_CN_hci,
      beta_vwc          = res$beta_vwc,          beta_vwc_hci          = res$beta_vwc_hci,
      beta_its_copies   = res$beta_its_copies,   beta_its_copies_hci   = res$beta_its_copies_hci,
      beta_its_richness = res$beta_its_richness, beta_its_richness_hci = res$beta_its_richness_hci,
      beta_sap_pct      = res$beta_sap_pct,      beta_sap_pct_hci      = res$beta_sap_pct_hci,
      beta_pine_ba      = res$beta_pine_ba,      beta_pine_ba_hci      = res$beta_pine_ba_hci,
      beta_oak_ba       = res$beta_oak_ba,       beta_oak_ba_hci       = res$beta_oak_ba_hci,
      beta_maple_ba     = res$beta_maple_ba,     beta_maple_ba_hci     = res$beta_maple_ba_hci,
      stringsAsFactors = FALSE
    )
  })
  results_df <- do.call(rbind, Filter(Negate(is.null), results_list))

  write.csv(results_df[, !names(results_df) %in% "section"],
            file.path(out_dir, "17_model_comparison_table_speciesBA.csv"), row.names = FALSE)
  cat("CSV saved to", file.path(out_dir, "17_model_comparison_table_speciesBA.csv"), "\n")

  # === kable visualization ===

  p_cell <- function(p) {
    txt <- ifelse(is.na(p), "—",
                  ifelse(p < 0.001, "<0.001", sprintf("%.4f", p)))
    ifelse(!is.na(p) & p < 0.05,
           cell_spec(txt, bold = TRUE, color = "firebrick", format = "html"),
           txt)
  }

  aic_cell <- function(a, best, which_m) {
    txt <- ifelse(is.na(a), "—", sprintf("%.1f", a))
    ifelse(!is.na(best) & best == which_m,
           cell_spec(txt, bold = TRUE, background = "#c8f5d8", color = "seagreen", format = "html"),
           txt)
  }

  # Beta cell: all estimates from M3. in_best = logical vector; grey + italic when FALSE.
  # Bold when p < 0.05 regardless of in_best. ± as literal character avoids escaping issues.
  beta_cell_m3 <- function(b, hci, p, in_best) {
    mapply(function(bi, hi, pi, ib) {
      if (is.na(bi) || is.na(hi)) return("—")
      txt <- sprintf("%+.2f±%.2f", bi, hi)
      sig <- !is.na(pi) && pi < 0.05
      if (!ib) {
        cell_spec(txt, color = "gray70", italic = TRUE, bold = sig, format = "html")
      } else {
        col <- if (!is.na(bi) && bi > 0) "#1a5276" else "#7b241c"
        cell_spec(txt, bold = sig, color = col, format = "html")
      }
    }, b, hci, p, in_best, USE.NAMES = FALSE)
  }

  abiotic_in_best <- rep(TRUE, nrow(results_df))
  its_in_best     <- results_df$best_2aic %in% c("M2", "M3")
  ba_in_best      <- results_df$best_2aic == "M3"

  disp <- data.frame(
    Response          = results_df$Response,
    n                 = as.character(results_df$n),
    Family            = results_df$family,
    Zeros             = sprintf("%.0f%%", results_df$zero_pct * 100),
    SW_p              = p_cell(results_df$sw_p),
    Best              = results_df$best_2aic,
    M1_R2             = ifelse(is.na(results_df$M1_R2), "—", sprintf("%.3f", results_df$M1_R2)),
    M2_R2             = ifelse(is.na(results_df$M2_R2), "—", sprintf("%.3f", results_df$M2_R2)),
    M3_R2             = ifelse(is.na(results_df$M3_R2), "—", sprintf("%.3f", results_df$M3_R2)),
    AIC_M1            = aic_cell(results_df$AIC_M1, results_df$best_2aic, "M1"),
    AIC_M2            = aic_cell(results_df$AIC_M2, results_df$best_2aic, "M2"),
    AIC_M3            = aic_cell(results_df$AIC_M3, results_df$best_2aic, "M3"),
    beta_pH           = beta_cell_m3(results_df$beta_pH,           results_df$beta_pH_hci,           results_df$m3_pH_p,           abiotic_in_best),
    beta_CN           = beta_cell_m3(results_df$beta_CN,           results_df$beta_CN_hci,           results_df$m3_CN_p,           abiotic_in_best),
    beta_vwc          = beta_cell_m3(results_df$beta_vwc,          results_df$beta_vwc_hci,          results_df$m3_vwc_p,          abiotic_in_best),
    beta_its_copies    = beta_cell_m3(results_df$beta_its_copies,    results_df$beta_its_copies_hci,    results_df$m3_its_copies_p,    its_in_best),
    beta_its_richness  = beta_cell_m3(results_df$beta_its_richness,  results_df$beta_its_richness_hci,  results_df$m3_its_richness_p,  its_in_best),
    beta_sap_pct      = beta_cell_m3(results_df$beta_sap_pct,      results_df$beta_sap_pct_hci,      results_df$m3_sap_pct_p,   its_in_best),
    beta_pine_ba      = beta_cell_m3(results_df$beta_pine_ba,      results_df$beta_pine_ba_hci,      results_df$m3_pine_ba_p,   ba_in_best),
    beta_oak_ba       = beta_cell_m3(results_df$beta_oak_ba,       results_df$beta_oak_ba_hci,       results_df$m3_oak_ba_p,    ba_in_best),
    beta_maple_ba     = beta_cell_m3(results_df$beta_maple_ba,     results_df$beta_maple_ba_hci,     results_df$m3_maple_ba_p,  ba_in_best),
    stringsAsFactors  = FALSE
  )

  col_names_html <- c(
    "Response", "n", "Family", "Zeros", "S-W p",
    "Best",
    "<b>M1</b><br><i>abiotic</i>",
    "<b>M2</b><br><i>abiotic +<br>fungal</i>",
    "<b>M3</b><br><i>M2 +<br>basal area</i>",
    "<b>M1</b><br><i>abiotic</i>",
    "<b>M2</b><br><i>abiotic +<br>fungal</i>",
    "<b>M3</b><br><i>M2 +<br>basal area</i>",
    "pH", "C:N", "VWC", "ITS<br>copies", "ITS<br>richness", "Saprotroph<br>%",
    "Pine<br>BA", "Oak<br>BA", "Maple<br>BA"
  )

  sec_rows <- list(
    Total     = range(which(results_df$section == "Total")),
    Origin    = range(which(results_df$section == "Origin")),
    Substrate = range(which(results_df$section == "Substrate"))
  )

  kt <- kable(disp, format = "html", escape = FALSE,
              col.names = col_names_html,
              align     = c("l", "c", "c", "c", "c",
                            "c",
                            "c", "c", "c",
                            "c", "c", "c",
                            "c", "c", "c", "c", "c", "c", "c", "c", "c")) %>%
    kable_paper(c("hover", "striped"), full_width = TRUE, font_size = 11) %>%
    add_header_above(
      c(" " = 3,
        "Diagnostics" = 2,
        "Model" = 1,
        "R²" = 3,
        "AIC" = 3,
        "M3 Std. β ± 95% CI" = 9),
      escape = FALSE, bold = TRUE,
      background = c("white", "#f9e4b7", "#d4e6f1", "#d5f5e3", "#d5f5e3", "#e8daef")
    ) %>%
    pack_rows("Total",     sec_rows$Total[1],     sec_rows$Total[2],     bold = TRUE) %>%
    pack_rows("Origin",    sec_rows$Origin[1],    sec_rows$Origin[2],    bold = TRUE) %>%
    pack_rows("Substrate", sec_rows$Substrate[1], sec_rows$Substrate[2], bold = TRUE) %>%
    column_spec(1, bold = TRUE, width = "9em") %>%
    column_spec(2:3, width = "4em") %>%
    column_spec(4,  border_left = "2px solid #777") %>%   # Diagnostics
    column_spec(6,  border_left = "2px solid #777") %>%   # Model (Best)
    column_spec(7,  border_left = "2px solid #777") %>%   # R²
    column_spec(10, border_left = "2px solid #777") %>%   # AIC
    column_spec(13, border_left = "2px solid #777") %>%   # M3 betas
    footnote(
      general = paste0(
        "<i>All betas from M3 (full model; Wald tests). <i>",
        "<i>Grey italic β = predictor not in best AIC model; bold β = p < 0.05 (M3 Wald). <i>",
        "<i>Green AIC = best model (2-ΔAIC rule). BA = basal area (m² per m²). <i>",
        "<i>Gaussian β: sd(x)/sd(y) | Tw-GLM β: sd(x)×coef [log(μ) per SD of x]. <i>",
        "<i>R²: r² or cor(fitted,obs)². Gaussian* = Tweedie fallback. <i>"
      ),
      escape = FALSE, footnote_as_chunk = TRUE
    )

  # Build self-contained HTML (no pandoc): inline the bundled lightable CSS
  lightable_css <- paste(readLines(
    system.file("lightable-0.0.1/lightable.css", package = "kableExtra"), warn = FALSE
  ), collapse = "\n")

  html_str <- paste0(
    '<!DOCTYPE html><html><head><meta charset="UTF-8">',
    '<style>', lightable_css, '</style>',
    '<style>',
    'body { display: inline-block; padding: 20px; background: white; font-family: Arial, Helvetica, sans-serif; }',
    'table { border-collapse: collapse; }',
    'th, td { white-space: nowrap; }',
    '</style>',
    '</head><body>',
    as.character(kt),
    '</body></html>'
  )

  html_path <- file.path(out_dir, "17_model_comparison_table_speciesBA.html")
  writeLines(html_str, html_path, useBytes = TRUE)
  cat("HTML saved to", html_path, "\n")

  png_path <- file.path(out_dir, "17_model_comparison_table_speciesBA.png")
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
}
