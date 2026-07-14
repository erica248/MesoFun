# Build the "v2" tidy long table for Figures 1 & 2, using the richer external CAZy
# lookup table (Origin/Substrate/Decay_type_signal, with some families mapping to
# multiple origin/substrate combinations). Multi-mapped families are intentionally
# NOT deduplicated here: a left_join against a lookup with >1 row per family naturally
# expands that family into multiple tagged rows (one per mapping) — exactly what
# Figure 1's "count a multifunctional family in every relevant panel" design needs.

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
})
source("R/00_config.R")

NORM_METHOD <- "log_genome_equiv"  # log((count+1)/(orthodb_geo_mean+1))

# --- per-sample family counts, long ---
mat <- read.delim(PATH_CAZY_MATRIX, check.names = FALSE)
cazy_counts <- mat %>%
  pivot_longer(-family, names_to = "sample", values_to = "count") %>%
  mutate(family_base = str_remove(family, "_[0-9]+$"))

# --- sample metadata ---
stakes <- read.csv(PATH_STAKES) %>%
  filter(metagenomics == "yes") %>%
  select(stake, stand_type) %>%
  mutate(stand_type = ifelse(stand_type == "ash or elm", "ash", stand_type))

cazy_counts <- cazy_counts %>%
  mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
  left_join(stakes, by = "stake")

n_unmatched <- sum(is.na(cazy_counts$stand_type))
if (n_unmatched > 0) {
  warning(n_unmatched, " rows did not match a stand_type.")
}

# --- new lookup table, deduplicated at (family_base, Origin, Substrate) ---
lookup_raw <- read.csv(PATH_LOOKUP_CSV_V2, check.names = FALSE)
lookup <- lookup_raw %>%
  transmute(
    family_base       = str_remove(family, "_[0-9]+$"),
    origin            = origin,
    substrate         = compound,
    decay_type_signal = decay_type_signal
  ) %>%
  distinct(family_base, origin, substrate, .keep_all = TRUE)

cat("Lookup table:", nrow(lookup_raw), "rows ->", nrow(lookup), "after dedup.\n")

dup_check <- lookup %>% count(family_base) %>% filter(n > 1)
cat("Multi-mapped base families (>1 origin/substrate row):", nrow(dup_check), "\n")

# --- join: multi-mapped families expand into multiple tagged rows ---
cazy_long_v2 <- cazy_counts %>%
  left_join(lookup, by = "family_base", relationship = "many-to-many") %>%
  mutate(
    origin = replace_na(origin, "Unclassified/other"),
    substrate = replace_na(substrate, "Unclassified/other")
  )

cat("cazy_counts rows:", nrow(cazy_counts), "-> cazy_long_v2 rows:", nrow(cazy_long_v2),
    "(expansion from multi-mapped families)\n")

norm_mat <- read.delim(PATH_CAZY_MATRIX_NORM, check.names = FALSE) %>%
  tidyr::pivot_longer(-family, names_to = "sample", values_to = "log_genome_equiv_count")

orthodb <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE) %>%
  select(sample, orthodb_geo_mean)

cazy_long_v2 <- cazy_long_v2 %>%
  left_join(norm_mat, by = c("family", "sample")) %>%
  left_join(orthodb,  by = "sample")

saveRDS(cazy_long_v2, PATH_CAZY_LONG_V2_RDS)
cat("Saved", PATH_CAZY_LONG_V2_RDS, "\n")
