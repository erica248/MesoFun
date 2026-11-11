# Supplemental Table X: spatial checks on the CAZyme results.
#
# Two questions:
#   1. Are the CAZymes spatially autocorrelated? (i.e. are stakes near each other more alike?)
#        -> Moran's I on each CAZyme total and each predictor
#        -> for composition: Moran's I on the first two PCoA axes, plus a Mantel test
#   2. Do the Figure 3a predictor effects hold up once we control for space?
#        -> dbRDA of each response on the predictors, once as-is and once with stand held constant
#
# Responses: the 10 Figure 3a CAZyme totals (one number per stake) and CAZyme family composition
# (all families, and just the annotated ones).
#
# Run from MetaG/Metagenome_Analysis/ (run_all.R does this).
# Outputs go to figures/SupplementalTableX_CazymeSpatialStats/

suppressMessages({
  library(dplyr)
  library(stringr)
  library(vegan)       # dbrda, mantel, vegdist
  library(ape)         # Moran.I
  library(knitr)       # kable (summary table)
  library(kableExtra)
})
source("R/00_config.R")  # file paths and data-reading helpers

SEED         <- 17
N_PERM       <- 9999   # permutations for the dbRDA and Mantel tests
MIN_FAM_HITS <- 20     # composition only keeps families with at least this many reads (same as Supp. Fig. 4h)
out_dir      <- paper_dir("spatial_stats")

# Predictors. This is the Figure 3a M3 model, run twice: once with AM basal area (the real Figure 3a
# model) and once swapping in AM stem density. They're correlated (r = 0.54), so we don't put both in
# one model, they'd just steal each other's signal.
PREDICTOR_SETS <- list(
  "AM basal area"   = c("pH", "CN_ratio", "its_copies", "its_richness", "sap_pct", "am_ba"),
  "AM stem density" = c("pH", "CN_ratio", "its_copies", "its_richness", "sap_pct", "am_stems")
)
PREDICTORS  <- unique(unlist(PREDICTOR_SETS))  # all 7, for the Moran's I checks
PRED_LABELS <- c(pH = "pH", CN_ratio = "C:N", its_copies = "ITS copies", its_richness = "ITS richness",
                 sap_pct = "Saprotroph rel. abund.", am_ba = "AM basal area", am_stems = "AM stem density")

# The 10 Figure 3a CAZyme totals. origin/substrate say which families get summed (NA = don't filter).
RESPONSES <- data.frame(
  name      = c("Total CAZy", "Plant Biomass", "Fungal Biomass", "Bacterial Biomass",
                "Cellulose", "Hemicellulose", "Lignin", "Chitin", "Glucans", "Peptidoglycan"),
  origin    = c(NA, "Plant Biomass", "Fungal Biomass", "Bacterial Biomass",
                "Plant Biomass", "Plant Biomass", "Plant Biomass",
                "Fungal Biomass", "Fungal Biomass", "Bacterial Biomass"),
  substrate = c(NA, NA, NA, NA,
                "Cellulose", "Hemicellulose", "Lignin", "Chitin", "Glucans", "Peptidoglycan")
)


# ── Stakes: coordinates, stand and predictors ─────────────────────────────────

# ITS copy number from qPCR (the stake ID gets rebuilt from column/row numbers, e.g. "06-12")
its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%  # strip commas/spaces from numbers like "1,234"
  select(stake, its_copies)

# saprotroph relative abundance = saprotroph ITS reads / all ITS reads, per stake
sap_pct <- read.csv(PATH_ITS_CLEAN, check.names = FALSE) %>%
  group_by(stake) %>%
  summarise(sap_pct = sum(read_count[grepl("saprotroph", primary_lifestyle, ignore.case = TRUE)], na.rm = TRUE) /
                      sum(read_count, na.rm = TRUE))

# stakes.csv has the stand each stake belongs to
stakes_csv <- read.csv(PATH_STAKES, check.names = FALSE, fileEncoding = "UTF-8-BOM")

# one row per metagenome stake, with everything we need
stakes <- read_stake_data() %>%
  filter(metagenomics == "yes") %>%
  select(stake, x, y, stand_type, pH, CN_ratio, its_richness = ITS_OTU_richness,
         am_ba = AM_basal_area_cm2_per_m2, am_stems = AM_stems_per_m2) %>%
  left_join(its_qpcr, by = "stake") %>%
  left_join(sap_pct,  by = "stake") %>%
  arrange(stake) %>%
  as.data.frame()
stakes <- stakes[complete.cases(stakes[, c(PREDICTORS, "x", "y")]), ]  # drop stakes missing anything
stakes$stand <- factor(stakes_csv$stand[match(stakes$stake, stakes_csv$stake)])
stopifnot(!any(is.na(stakes$stand)))  # every stake should have a stand
cat("Stakes:", nrow(stakes), " Stand sizes:", paste(table(stakes$stand), collapse = ", "), "\n")

# save which stake is in which stand (goes into the Excel file too)
write.csv(stakes[order(stakes$stand, stakes$stake), c("stake", "stand", "stand_type", "x", "y", "am_ba", "am_stems")],
          file.path(out_dir, "stands.csv"), row.names = FALSE)


# ── CAZyme responses ──────────────────────────────────────────────────────────

cazy_long <- readRDS(PATH_CAZY_LONG_V2_RDS) %>% filter(stand_type %in% STAND_ORDER)
stake_of  <- function(sample) str_extract(sample, "\\d{2}-\\d{2}")  # pull "06-12" out of a sample name

# genes per genome for one CAZyme total = summed read counts of its families / the sample's genome equivalents
genes_per_genome <- function(origin, substrate) {
  if (is.na(origin)) {
    d <- read_total_cazy_pgc()  # Total CAZy: every family in the read-mapping matrix, annotated or not
  } else {
    d <- cazy_long[cazy_long$origin == origin, ]
    if (!is.na(substrate)) d <- d[d$substrate == substrate, ]
    # a family with several substrates shows up once per substrate, so drop duplicates before summing
    d <- unique(d[, c("sample", "family", "count", "orthodb_geo_mean")])
    d <- d %>% group_by(sample) %>% summarise(pgc = sum(count) / first(orthodb_geo_mean))
  }
  d$pgc[match(stakes$stake, stake_of(d$sample))]  # line the values up with the stakes table
}

# matrix of the 10 totals: one row per stake, one column per total
cazy <- sapply(seq_len(nrow(RESPONSES)), function(i) genes_per_genome(RESPONSES$origin[i], RESPONSES$substrate[i]))
dimnames(cazy) <- list(stakes$stake, RESPONSES$name)
stopifnot(all(is.finite(cazy)))

# family composition: genes per genome of every family with >= 20 reads, one row per stake
cazy_mat <- read_cazy_matrix(PATH_CAZY_MATRIX)                  # families x samples, raw read counts
orthodb  <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE)    # genome equivalents per sample
samples  <- unique(cazy_long$sample)
samples  <- samples[match(stakes$stake, stake_of(samples))]      # same order as the stakes table
keep     <- rowSums(cazy_mat[, samples]) >= MIN_FAM_HITS
genome_eq   <- orthodb$orthodb_geo_mean[match(samples, orthodb$sample)]
composition <- t(sweep(as.matrix(cazy_mat[keep, samples]), 2, genome_eq, "/"))  # divide each sample by its genome eq., then flip to stakes x families
dimnames(composition) <- list(stakes$stake, cazy_mat$family[keep])

# "annotated" = families with a plant, fungal or bacterial origin in the lookup table
annotated <- unique(cazy_long$family[cazy_long$origin != "Unclassified/other"])
COMPOSITIONS <- list(
  "All CAZyme composition"       = composition,
  "Annotated CAZyme composition" = composition[, colnames(composition) %in% annotated]
)
for (cn in names(COMPOSITIONS)) cat(cn, ":", ncol(COMPOSITIONS[[cn]]), "families\n")

# How different is each pair of stakes, for each response?
# Totals: plain difference (Euclidean), which makes dbRDA the same as an ordinary regression.
# Composition: Bray-Curtis dissimilarity.
response_dist <- c(
  setNames(lapply(RESPONSES$name, function(r) dist(cazy[, r])), RESPONSES$name),
  lapply(COMPOSITIONS, vegdist, method = "bray")
)


# ── 1. Spatial autocorrelation ────────────────────────────────────────────────

# Moran's I: basically a correlation between each stake's value and its neighbours' values.
#   I clearly above -1/(n-1) (about -0.04 here) = nearby stakes are alike (clumped)
#   I around -0.04                              = no spatial pattern
# "Neighbours" are weighted by 1 / distance, so stakes 20 m apart count way more than stakes 300 m apart.
geo_dist <- dist(stakes[, c("x", "y")])  # metres between every pair of stakes
w <- 1 / as.matrix(geo_dist)
diag(w) <- 0                             # a stake isn't its own neighbour

# run Moran's I on one set of values and return a tidy row
moran_row <- function(variable, type, statistic, values) {
  m <- Moran.I(values, w)  # observed I, expected I, and a two-sided p-value
  data.frame(variable = variable, type = type, statistic = statistic,
             value = m$observed, expected = m$expected, p = m$p.value)
}

auto_df <- NULL

# each predictor (mainly to see which ones are clumped in space)
for (p in PREDICTORS) {
  auto_df <- rbind(auto_df, moran_row(p, "Predictor", "Moran's I", stakes[[p]]))
}

# each CAZyme total
for (r in RESPONSES$name) {
  auto_df <- rbind(auto_df, moran_row(r, "CAZyme total", "Moran's I", cazy[, r]))
}

# composition
for (cn in names(COMPOSITIONS)) {
  # Moran's I needs one number per stake, so squash the community down to PCoA axes 1 and 2
  axes <- cmdscale(response_dist[[cn]], k = 2)
  auto_df <- rbind(auto_df,
                   moran_row(cn, "Composition", "Moran's I, PCoA axis 1", axes[, 1]),
                   moran_row(cn, "Composition", "Moran's I, PCoA axis 2", axes[, 2]))

  # Mantel test: the whole-community version. Do stakes that are closer in space also have
  # more similar composition? (correlates the Bray-Curtis matrix with the distance matrix)
  set.seed(SEED)
  mt <- mantel(response_dist[[cn]], geo_dist, permutations = N_PERM)
  auto_df <- rbind(auto_df, data.frame(variable = cn, type = "Composition",
                                       statistic = "Mantel r (vs. geographic distance)",
                                       value = mt$statistic, expected = 0, p = mt$signif))
}

write.csv(auto_df, file.path(out_dir, "spatial_autocorrelation.csv"), row.names = FALSE)


# ── 2. Predictor effects, with and without stand ──────────────────────────────

# For every response, two dbRDA models:
#   "No spatial control":  distance ~ predictors                     (the Figure 3a question)
#   "Stand held constant": distance ~ predictors + Condition(stand)  (stand differences removed first)
# Condition(stand) soaks up everything that differs between stands, so the predictors only get
# credit for differences between stakes within the same stand.
# Each predictor is tested after all the others (by = "margin"), with a permutation p-value.
# For the totals we also grab the standardized beta from the same model as a plain lm(), which
# gives the direction and size of the effect (dbRDA's F only says how strong the evidence is).

# standardized beta: change in the response (in SDs) for a 1 SD increase in each predictor
std_beta <- function(values, preds, with_stand) {
  d <- stakes
  d$response <- values  # called "response" because stakes already has a "y" (the coordinate)
  f <- as.formula(paste("response ~", paste(preds, collapse = " + "), if (with_stand) "+ stand"))
  coef(lm(f, data = d))[preds] * sapply(stakes[preds], sd) / sd(values)
}

dbrda_df <- NULL
for (set in names(PREDICTOR_SETS)) {            # AM basal area model, then AM stem density model
  preds <- PREDICTOR_SETS[[set]]
  rhs   <- paste(preds, collapse = " + ")       # "pH + CN_ratio + ... + am_ba"

  for (r in names(response_dist)) {             # the 10 totals, then the 2 compositions
    d <- response_dist[[r]]

    models <- list(
      "No spatial control"  = dbrda(as.formula(paste("d ~", rhs)), data = stakes),
      "Stand held constant" = dbrda(as.formula(paste("d ~", rhs, "+ Condition(stand)")), data = stakes)
    )

    for (model in names(models)) {
      set.seed(SEED)  # same permutations every time, so results are reproducible
      a <- as.data.frame(anova(models[[model]], by = "margin", permutations = N_PERM))[preds, ]

      # betas only make sense for the totals (composition has no single direction)
      beta <- if (r %in% RESPONSES$name) std_beta(cazy[, r], preds, model == "Stand held constant") else NA

      dbrda_df <- rbind(dbrda_df, data.frame(
        predictor_set = set, response = r, model = model, term = preds,
        Df = a$Df, F = a$F, p = a$`Pr(>F)`, beta_std = beta))
    }
  }
}
rownames(dbrda_df) <- NULL
write.csv(dbrda_df, file.path(out_dir, "spatial_dbRDA.csv"), row.names = FALSE)
cat("CSVs saved to", out_dir, "\n")


# ── Summary table (HTML + PNG) ────────────────────────────────────────────────

# little helpers for the table cells: format p, and bold anything under 0.05
heavy_css <- "-webkit-text-stroke: 0.45px currentColor;"  # makes bold text a bit heavier in the PNG
p_text  <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)
bold_if <- function(txt, p) {
  if (!is.na(p) && p < 0.05) cell_spec(txt, bold = TRUE, format = "html", extra_css = heavy_css) else txt
}

# "value (p)" for an autocorrelation result, or a dash if there isn't one
stat_cell <- function(variable, statistic) {
  a <- auto_df[auto_df$variable == variable & auto_df$statistic == statistic, ]
  if (nrow(a) != 1) return("—")
  bold_if(sprintf("%+.2f (%s)", a$value, p_text(a$p)), a$p)
}

# dbRDA p for one predictor. AM stem density comes from its own model; everything else from the
# AM basal area (Figure 3a) model.
p_cell <- function(r, model, term) {
  set <- if (term == "am_stems") "AM stem density" else "AM basal area"
  p <- dbrda_df$p[dbrda_df$predictor_set == set & dbrda_df$response == r &
                  dbrda_df$model == model & dbrda_df$term == term]
  if (length(p) != 1) return("—")
  bold_if(p_text(p), p)
}
TABLE_TERMS <- c(PREDICTOR_SETS[["AM basal area"]], "am_stems")  # the 6 Figure 3a predictors + AM stem density

# one row per response
resp_names <- names(response_dist)
disp <- data.frame(
  Response = resp_names,
  # Moran's I of the total itself, or of PCoA axis 1 for composition
  moran    = sapply(resp_names, function(r) {
               if (r %in% names(COMPOSITIONS)) stat_cell(r, "Moran's I, PCoA axis 1") else stat_cell(r, "Moran's I")
             }),
  mantel   = sapply(resp_names, stat_cell, statistic = "Mantel r (vs. geographic distance)"),
  row.names = NULL
)
for (pr in TABLE_TERMS) {  # two columns per predictor: without and with stand
  disp[[paste(pr, "free")]]  <- sapply(resp_names, p_cell, model = "No spatial control",  term = pr)
  disp[[paste(pr, "stand")]] <- sapply(resp_names, p_cell, model = "Stand held constant", term = pr)
}

# add the predictors at the bottom, with just their Moran's I
pred_rows <- data.frame(Response = PRED_LABELS[PREDICTORS],
                        moran = sapply(PREDICTORS, stat_cell, statistic = "Moran's I"), row.names = NULL)
pred_rows[setdiff(names(disp), names(pred_rows))] <- "—"
disp <- rbind(disp, pred_rows[names(disp)])

n_tot   <- nrow(RESPONSES)
n_comp  <- length(COMPOSITIONS)
n_terms <- length(TABLE_TERMS)
term_headers <- PRED_LABELS[TABLE_TERMS]
term_headers["am_stems"] <- "AM stem density (in place of basal area)"

kt <- kable(disp, format = "html", escape = FALSE,
            col.names = c("Response", "Moran's I", "Mantel r",
                          rep(c("No spatial<br>control", "Stand held<br>constant"), n_terms)),
            align = c("l", rep("c", ncol(disp) - 1))) %>%
  kable_paper(c("hover", "striped"), full_width = TRUE, font_size = 11, html_font = "Arial") %>%
  add_header_above(c(" " = 1, "1. Spatial autocorrelation (p)" = 2, setNames(rep(2, n_terms), term_headers)),
                   bold = TRUE) %>%
  add_header_above(c(" " = 3, "2. dbRDA p-value of each predictor (after all others)" = 2 * n_terms), bold = TRUE) %>%
  pack_rows("CAZyme totals (Euclidean)", 1, n_tot, bold = TRUE) %>%
  pack_rows("Family composition (Bray-Curtis)", n_tot + 1, n_tot + n_comp, bold = TRUE) %>%
  pack_rows("Predictors", n_tot + n_comp + 1, nrow(disp), bold = TRUE) %>%
  column_spec(1, bold = TRUE, width = "11em") %>%
  column_spec(c(2, seq(4, 2 + 2 * n_terms, by = 2)), border_left = "2px solid #777") %>%  # lines between column groups
  footnote(general = paste0(
    "Bold: p < 0.05. Moran's I with inverse-distance weights between stakes (ape::Moran.I, two-sided); ",
    "for composition, on PCoA axis 1 (axis 2 in the CSV). Mantel: Bray-Curtis vs. geographic distance (",
    N_PERM, " permutations). dbRDA: each predictor tested after all others (", N_PERM, " permutations), ",
    "without spatial control or with the seven stands held constant (partial dbRDA). Predictors are the ",
    "Figure 3a M3 set (with AM basal area); AM stem density is from a parallel model with stem density in ",
    "place of basal area. Composition: families with ≥ ", MIN_FAM_HITS, " reads; all (", ncol(COMPOSITIONS[[1]]),
    ") or annotated with a plant, fungal or bacterial origin (", ncol(COMPOSITIONS[[2]]), "). ",
    "Peptidoglycan is the only Bacterial Biomass substrate."), general_title = "", escape = FALSE)

# write the HTML, then screenshot it to a PNG
css <- paste(readLines(system.file("lightable-0.0.1/lightable.css", package = "kableExtra"), warn = FALSE),
             collapse = "\n")
html_path <- file.path(out_dir, "SupplementalTableX_spatial_table.html")
png_path  <- file.path(out_dir, "SupplementalTableX_spatial_table.png")
writeLines(paste0('<!DOCTYPE html><html><head><meta charset="UTF-8"><style>', css, '</style>',
                  '<style>body { display: inline-block; padding: 20px; background: white; } ',
                  'table { border-collapse: collapse; } th, td { white-space: nowrap; }</style></head><body>',
                  as.character(kt), '</body></html>'), html_path, useBytes = TRUE)
tryCatch(webshot2::webshot(url = paste0("file://", normalizePath(html_path)), file = png_path,
                           vwidth = 3800, zoom = 3, delay = 1, selector = "body"),
         error = function(e) cat("PNG export failed:", conditionMessage(e), "\n"))
cat("Table saved to", html_path, "and", png_path, "\n")
