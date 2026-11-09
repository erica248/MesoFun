# Spatial checks on Table 17, PERMANOVA approach (after Kennedy & Thompson, 03_soils_analyses.R,
# section 8.5), for the Table 17 CAZy responses and for CAZyme family composition (Figure 12).
# Predictors are those of Table 17 M3 (pH, C:N, ITS copies, ITS richness, saprotroph relative
# abundance, AM basal area). The M3 fits and the main table are unchanged.
#
# "Site" is the stand: the seven spatial clusters of stakes (stakes within 30 m, single linkage),
# which match the stand numbering in data/stakes.csv. Each stake is one sample, so stake itself
# cannot be a stratum. One stand (stake 12-08) has a single stake.
#   1. Stand only:      response ~ stand. Share of variance among stands.
#   2. Stand stratum:   response ~ predictors, permutations only within stands, each predictor
#                       after all others. Credits predictors only with within-stand association.
#   3. Stand first:     response ~ stand + predictors, free permutations. Stand tested first
#                       (sequential); each predictor after stand and all other predictors
#                       (marginal), so predictor order does not matter, unlike the reference.
#   Unrestricted M3 (free permutations, marginal) is included for comparison.
# Univariate responses use Euclidean distance (the same F as the Table 17 linear model);
# composition uses Bray-Curtis on genes per genome, families with >= 20 hits (as in Figure 12).
#
# Moran's I (inverse-distance weights) on residuals of the unrestricted and stand-first models.
# Univariate: model residuals, with a Monte Carlo null (iid errors through the model design).
# Composition: residuals from regressing a Euclidean embedding of Bray-Curtis (PCoA with Cailliez
# correction) on the predictors; Moran's I on the first residual axes and a Mantel test of
# residual against geographic distance. The reference used distances to site centroids, which
# ignore the predictors and are undefined for a one-stake stand.
# Stand membership is written to 17_spatial_permanova_stands.csv; 17_spatial_permanova_xlsx.py packages
# the results into 17_spatial_permanova_results.xlsx.
# Outputs to figures/17/ as 17_spatial_permanova_*

suppressMessages({
  library(dplyr)
  library(stringr)
  library(vegan)
  library(permute)
  library(ape)
  library(knitr)
  library(kableExtra)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_spatial.R")

N_PERM        <- 9999
N_MC          <- 9999
N_RESID_AXES  <- 3
MIN_FAM_HITS  <- 20
SEED          <- 17
PREDICTORS    <- c("pH", "CN_ratio", "its_copies", "its_richness", "sap_pct", "am_ba")
PRED_LABELS   <- c(pH = "pH", CN_ratio = "C:N", its_copies = "ITS copies", its_richness = "ITS richness",
                   sap_pct = "Saprotroph rel. abund.", am_ba = "AM basal area")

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

# ── Data: same stakes and predictors as Table 17 ──────────────────────────────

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
  left_join(sap_pct_df, by = "stake") %>%
  arrange(stake) %>%
  as.data.frame()
stake_env <- stake_env[complete.cases(stake_env[, c(PREDICTORS, "x", "y")]), ]
stake_env$stand <- factor(spatial_blocks(stake_env$x, stake_env$y))
rownames(stake_env) <- stake_env$stake

cazy_long_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS) %>% filter(stand_type %in% STAND_ORDER)
stake_of <- function(sample) str_extract(sample, "\\d{2}-\\d{2}")

responses <- sapply(RESPONSE_DEFS, function(rd) {
  d <- agg_pgc(cazy_long_v2, rd$origin, rd$substrate)
  d$pgc[match(stake_env$stake, stake_of(d$sample))]
})
colnames(responses) <- vapply(RESPONSE_DEFS, `[[`, character(1), "name")
stopifnot(all(is.finite(responses)))

# CAZyme family composition, as in Figure 12
cazy_mat_raw <- read_cazy_matrix(PATH_CAZY_MATRIX)
orthodb      <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE)
samples      <- unique(cazy_long_v2$sample)
samples      <- samples[match(stake_env$stake, stake_of(samples))]
fam_hits     <- rowSums(cazy_mat_raw[, samples])
composition  <- t(sweep(as.matrix(cazy_mat_raw[fam_hits >= MIN_FAM_HITS, samples]), 2,
                        orthodb$orthodb_geo_mean[match(samples, orthodb$sample)], "/"))
rownames(composition) <- stake_env$stake
bray <- vegdist(composition, method = "bray")

cat("Stakes:", nrow(stake_env), " Stands:", paste(table(stake_env$stand), collapse = ", "),
    " Composition:", ncol(composition), "families\n")

out_dir <- file.path(FIG_DIR, "17")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stakes_csv <- read.csv(PATH_STAKES, check.names = FALSE, fileEncoding = "UTF-8-BOM")
stand_df <- data.frame(
  stake = stake_env$stake, x = stake_env$x, y = stake_env$y,
  stand_type = stake_raw_env$stand_type[match(stake_env$stake, stake_raw_env$stake)],
  stand = as.integer(stake_env$stand),
  stakes_csv_stand = stakes_csv$stand[match(stake_env$stake, stakes_csv$stake)],
  AM_basal_area_cm2_per_m2 = stake_env$am_ba
)
write.csv(stand_df[order(stand_df$stand, stand_df$stake), ],
          file.path(out_dir, "17_spatial_permanova_stands.csv"), row.names = FALSE)

# ── PERMANOVA models ──────────────────────────────────────────────────────────

pred_formula <- paste(PREDICTORS, collapse = " + ")

tidy_adonis <- function(res, response, model, terms = NULL) {
  df <- as.data.frame(res)
  df$term <- rownames(df)
  df <- df[!df$term %in% c("Residual", "Total"), ]
  if (!is.null(terms)) df <- df[df$term %in% terms, ]
  data.frame(response = response, model = model, term = df$term, Df = df$Df,
             R2 = df$R2, F = df$F, p = df$`Pr(>F)`, stringsAsFactors = FALSE, row.names = NULL)
}

run_permanovas <- function(dist_obj, response) {
  env <- stake_env
  f_pred  <- as.formula(paste("dist_obj ~", pred_formula))
  f_stand <- as.formula(paste("dist_obj ~ stand +", pred_formula))
  set.seed(SEED)
  stand_only <- adonis2(dist_obj ~ stand, data = env, permutations = N_PERM, by = "terms")
  set.seed(SEED)
  unrestricted <- adonis2(f_pred, data = env, permutations = N_PERM, by = "margin")
  set.seed(SEED)
  stratum <- adonis2(f_pred, data = env, by = "margin",
                     permutations = how(blocks = env$stand, nperm = N_PERM))
  set.seed(SEED)
  stand_first_seq <- adonis2(f_stand, data = env, permutations = N_PERM, by = "terms")
  set.seed(SEED)
  stand_first_marg <- adonis2(f_stand, data = env, permutations = N_PERM, by = "margin")
  rbind(
    tidy_adonis(stand_only,       response, "Stand only"),
    tidy_adonis(unrestricted,     response, "Unrestricted"),
    tidy_adonis(stratum,          response, "Stand stratum"),
    tidy_adonis(stand_first_seq,  response, "Stand first", terms = "stand"),
    tidy_adonis(stand_first_marg, response, "Stand first", terms = PREDICTORS)
  )
}

permanova_df <- do.call(rbind, c(
  lapply(colnames(responses), function(r) run_permanovas(dist(responses[, r]), r)),
  list(run_permanovas(bray, "CAZyme composition"))
))
write.csv(permanova_df, file.path(out_dir, "17_spatial_permanova_results.csv"), row.names = FALSE)
cat("CSV saved to", file.path(out_dir, "17_spatial_permanova_results.csv"), "\n")

# ── Moran's I on residuals ────────────────────────────────────────────────────

geo_dist <- as.matrix(dist(stake_env[, c("x", "y")]))
w_inv <- 1 / geo_dist
diag(w_inv) <- 0
w_rs <- w_inv / rowSums(w_inv)
moran_stat <- function(v) {
  z <- v - mean(v)
  sum(z * (w_rs %*% z)) / sum(z^2)
}

designs <- list(
  "Unrestricted" = model.matrix(as.formula(paste("~", pred_formula)), stake_env),
  "Stand first"  = model.matrix(as.formula(paste("~ stand +", pred_formula)), stake_env)
)

# Null distribution of Moran's I for residuals of each design (iid errors, same weights).
set.seed(SEED)
moran_null <- lapply(designs, function(X) {
  qx <- qr(X)
  apply(matrix(rnorm(nrow(X) * N_MC), nrow(X)), 2, function(e) moran_stat(qr.resid(qx, e)))
})
mc_p <- function(obs, null) {
  min(1, 2 * min((1 + sum(null <= obs)) / (length(null) + 1), (1 + sum(null >= obs)) / (length(null) + 1)))
}

moran_rows <- list()
for (model in names(designs)) {
  qx <- qr(designs[[model]])
  for (r in colnames(responses)) {
    obs <- moran_stat(qr.resid(qx, responses[, r]))
    moran_rows[[length(moran_rows) + 1]] <- data.frame(
      response = r, model = model, residual = "model residuals", moran_I = obs,
      expected = mean(moran_null[[model]]), p = mc_p(obs, moran_null[[model]]),
      mantel_r = NA_real_, stringsAsFactors = FALSE)
  }
  # Composition: Euclidean embedding of Bray-Curtis, residualized on the design
  emb <- cmdscale(bray, k = nrow(stake_env) - 1, eig = TRUE, add = TRUE)$points
  res <- qr.resid(qx, emb)
  axes <- prcomp(res, center = FALSE)$x[, seq_len(N_RESID_AXES), drop = FALSE]
  for (k in seq_len(N_RESID_AXES)) {
    obs <- moran_stat(axes[, k])
    moran_rows[[length(moran_rows) + 1]] <- data.frame(
      response = "CAZyme composition", model = model, residual = sprintf("residual axis %d", k),
      moran_I = obs, expected = mean(moran_null[[model]]), p = mc_p(obs, moran_null[[model]]),
      mantel_r = NA_real_, stringsAsFactors = FALSE)
  }
  set.seed(SEED)
  mt <- mantel(dist(res), as.dist(geo_dist), permutations = N_PERM)
  moran_rows[[length(moran_rows) + 1]] <- data.frame(
    response = "CAZyme composition", model = model, residual = "Mantel: residual vs. geographic distance",
    moran_I = NA_real_, expected = NA_real_, p = mt$signif, mantel_r = mt$statistic,
    stringsAsFactors = FALSE)
}
moran_df <- do.call(rbind, moran_rows)
write.csv(moran_df, file.path(out_dir, "17_spatial_permanova_residual_morans.csv"), row.names = FALSE)
cat("CSV saved to", file.path(out_dir, "17_spatial_permanova_residual_morans.csv"), "\n")

# ── Summary table ─────────────────────────────────────────────────────────────

heavy_css <- "-webkit-text-stroke: 0.45px currentColor;"
p_cell <- function(p) {
  if (is.na(p)) return("—")
  txt <- if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  if (p < 0.05) cell_spec(txt, bold = TRUE, format = "html", extra_css = heavy_css) else txt
}
get_val <- function(r, model, term, col) {
  v <- permanova_df[permanova_df$response == r & permanova_df$model == model & permanova_df$term == term, col]
  if (length(v) == 1) v else NA
}
first_moran <- function(r, model) {
  m <- moran_df[moran_df$response == r & moran_df$model == model & !is.na(moran_df$moran_I), ]
  m <- m[1, ]
  sprintf("%+.2f (%s)", m$moran_I, if (m$p < 0.001) "<0.001" else sprintf("%.2f", m$p))
}

resp_names <- c(colnames(responses), "CAZyme composition")
disp <- data.frame(
  Response = resp_names,
  stand_R2 = sprintf("%.2f", vapply(resp_names, get_val, numeric(1), model = "Stand only", term = "stand", col = "R2")),
  stand_p  = vapply(resp_names, function(r) p_cell(get_val(r, "Stand only", "stand", "p")), character(1)),
  stringsAsFactors = FALSE, row.names = NULL
)
for (pr in PREDICTORS) {
  for (model in c("Unrestricted", "Stand stratum", "Stand first")) {
    disp[[paste(pr, model)]] <- vapply(resp_names, function(r) p_cell(get_val(r, model, pr, "p")), character(1))
  }
}
disp$moran_unres <- vapply(resp_names, first_moran, character(1), model = "Unrestricted")
disp$moran_stand <- vapply(resp_names, first_moran, character(1), model = "Stand first")

col_names_html <- c("Response", "R²", "p",
                    rep(c("Free", "Stand<br>stratum", "Stand<br>first"), length(PREDICTORS)),
                    "Unrestricted", "Stand first")
header_preds <- setNames(rep(3, length(PREDICTORS)), PRED_LABELS[PREDICTORS])

kt <- kable(disp, format = "html", escape = FALSE, col.names = col_names_html,
            align = c("l", rep("c", ncol(disp) - 1))) %>%
  kable_paper(c("hover", "striped"), full_width = TRUE, font_size = 11, html_font = "Arial") %>%
  add_header_above(c(" " = 1, "Stand only" = 2, header_preds, "Residual Moran's I (p)" = 2),
                   bold = TRUE) %>%
  pack_rows("Table 17 responses (Euclidean)", 1, ncol(responses), bold = TRUE) %>%
  pack_rows("Family composition (Bray-Curtis)", ncol(responses) + 1, ncol(responses) + 1, bold = TRUE) %>%
  column_spec(1, bold = TRUE, width = "9em") %>%
  column_spec(c(2, seq(4, 3 + 3 * length(PREDICTORS), by = 3), 4 + 3 * length(PREDICTORS)),
              border_left = "2px solid #777") %>%
  footnote(general = paste0(
    "PERMANOVA p-values (", N_PERM, " permutations), each predictor marginal (after all others); bold: p < 0.05. ",
    "Free: no spatial term. Stand stratum: permutations within the seven stands (spatial clusters). ",
    "Stand first: stand in the model before the predictors. ",
    "Residual Moran's I: inverse-distance weights, Monte Carlo p; for composition, the first residual axis ",
    "(all axes and a Mantel test in the residual CSV). Peptidoglycan is the only Bacterial Biomass substrate."
  ), general_title = "", escape = FALSE)

lightable_css <- paste(readLines(
  system.file("lightable-0.0.1/lightable.css", package = "kableExtra"), warn = FALSE
), collapse = "\n")
html_str <- paste0(
  '<!DOCTYPE html><html><head><meta charset="UTF-8">',
  '<style>', lightable_css, '</style>',
  '<style>body { display: inline-block; padding: 20px; background: white; } ',
  'table { border-collapse: collapse; } th, td { white-space: nowrap; }</style>',
  '</head><body>', as.character(kt), '</body></html>'
)
html_path <- file.path(out_dir, "17_spatial_permanova_table.html")
writeLines(html_str, html_path, useBytes = TRUE)
cat("HTML saved to", html_path, "\n")

png_path <- file.path(out_dir, "17_spatial_permanova_table.png")
tryCatch(
  webshot2::webshot(url = paste0("file://", normalizePath(html_path, mustWork = TRUE)),
                    file = png_path, vwidth = 3200, zoom = 3, delay = 1, selector = "body"),
  error = function(e) cat("PNG export failed:", conditionMessage(e), "\nHTML is at:", html_path, "\n")
)
cat("PNG saved to", png_path, "\n")
