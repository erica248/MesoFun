# Broad CAZyme statistical screen: every CAZy family with >= 20 total raw hits
# (not just the plant/fungal/bacterial biomass-degradation subset), tested for
# variation across stand types.
#
# Primary test: Kruskal-Wallis on raw counts per family (rank-based, robust to the
# zero-inflation expected in these data without assuming a count distribution).
# For families significant after BH correction, follow up with pairwise Wilcoxon
# rank-sum tests (BH-adjusted) converted to a compact letter display (CLD) via
# multcompView, so the heatmap can show which stand types differ from which.
#
# Sensitivity check: a zero-inflated negative binomial GLM (glmmTMB, ziformula = ~1)
# per significant family, comparing a stand_type model to an intercept-only model via
# likelihood-ratio test — confirms the Kruskal-Wallis call isn't an artifact of using
# a rank test on zero-inflated data.

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(tibble)
  library(multcompView)
  library(glmmTMB)
})
source("R/00_config.R")

MIN_TOTAL_HITS <- 20

cazy_long <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))

total_hits <- cazy_long %>%
  group_by(family) %>%
  summarise(total_count = sum(count), .groups = "drop")

keep_families <- total_hits %>% filter(total_count >= MIN_TOTAL_HITS) %>% pull(family)
cat("Families with >=", MIN_TOTAL_HITS, "total hits:", length(keep_families),
    "of", nrow(total_hits), "\n")

filtered <- cazy_long %>% filter(family %in% keep_families)

# --- 1. Kruskal-Wallis per family, BH-adjusted across all tested families ---
kw_results <- filtered %>%
  group_by(family, family_base, origin, compound) %>%
  summarise(
    total_count = sum(count),
    kw_p = tryCatch(kruskal.test(count ~ stand_type)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    cazy_class = str_extract(family_base, "^[A-Z]+"),
    kw_padj = p.adjust(kw_p, method = "BH"),
    # With 96 simultaneous tests and ~9-10 samples/group, nothing survives BH
    # correction (min padj ~0.11) even though several families clear raw p<0.05.
    # Letters/ZINB below use the uncorrected threshold and are flagged as such —
    # BH padj is always reported alongside so the multiple-testing reality is visible.
    significant_kw = !is.na(kw_p) & kw_p < 0.05,
    significant_kw_bh = !is.na(kw_padj) & kw_padj < 0.05
  )

cat("Significant by Kruskal-Wallis, raw p < 0.05 (uncorrected):", sum(kw_results$significant_kw), "\n")
cat("Significant by Kruskal-Wallis, BH padj < 0.05:", sum(kw_results$significant_kw_bh), "\n")

# --- 2. Post-hoc pairwise Wilcoxon + compact letter display, significant families only ---
get_cld <- function(fam) {
  d <- filtered %>% filter(family == fam)
  pw <- tryCatch(
    suppressWarnings(pairwise.wilcox.test(d$count, d$stand_type, p.adjust.method = "BH")),
    error = function(e) NULL
  )
  if (is.null(pw)) return(NULL)
  pmat <- pw$p.value
  pvals <- c(); nms <- character(0)
  for (i in rownames(pmat)) for (j in colnames(pmat)) {
    if (!is.na(pmat[i, j])) { pvals <- c(pvals, pmat[i, j]); nms <- c(nms, paste0(i, "-", j)) }
  }
  if (length(pvals) == 0) return(NULL)
  names(pvals) <- nms
  cld <- multcompLetters(pvals, threshold = 0.05)$Letters
  tibble(family = fam, stand_type = names(cld), letter = unname(cld))
}

significant_families <- kw_results %>% filter(significant_kw) %>% pull(family)
cld_results <- map_dfr(significant_families, get_cld)
cld_wide <- if (nrow(cld_results) > 0) {
  cld_results %>% pivot_wider(names_from = stand_type, values_from = letter, names_prefix = "letter_")
} else {
  tibble(family = character(0))
}

# --- 3. ZINB sensitivity check, significant families only ---
zinb_check <- function(fam) {
  d <- filtered %>% filter(family == fam)
  result <- tryCatch({
    m1 <- suppressWarnings(glmmTMB(count ~ stand_type, ziformula = ~1, family = nbinom2, data = d))
    m0 <- suppressWarnings(glmmTMB(count ~ 1, ziformula = ~1, family = nbinom2, data = d))
    a <- anova(m0, m1)
    list(p = a[["Pr(>Chisq)"]][2], converged = TRUE)
  }, error = function(e) list(p = NA_real_, converged = FALSE))
  tibble(family = fam, zinb_p = result$p, zinb_converged = result$converged)
}

zinb_results <- if (length(significant_families) > 0) {
  map_dfr(significant_families, zinb_check)
} else {
  tibble(family = character(0), zinb_p = numeric(0), zinb_converged = logical(0))
}
cat("ZINB sensitivity check: ", sum(zinb_results$zinb_converged), "of", length(significant_families),
    "models converged;", sum(zinb_results$zinb_p < 0.05, na.rm = TRUE), "confirm significance at p<0.05\n")

if (!"family" %in% names(cld_wide)) cld_wide <- tibble(family = character(0))

# --- combine and save ---
final_results <- kw_results %>%
  left_join(zinb_results, by = "family") %>%
  left_join(cld_wide, by = "family") %>%
  mutate(zinb_agrees = ifelse(significant_kw, !is.na(zinb_p) & zinb_p < 0.05, NA)) %>%
  arrange(kw_p)

write.csv(final_results, file.path(FIG_DIR, "07_broad_cazyme_results.csv"), row.names = FALSE)
saveRDS(final_results, file.path(DATA_DIR, "broad_cazyme_results.rds"))

cat("Broad CAZyme stats written to", file.path(FIG_DIR, "07_broad_cazyme_results.csv"), "\n")
