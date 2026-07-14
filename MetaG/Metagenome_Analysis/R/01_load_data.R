# Build a tidy, fully-joined long table of CAZyme family counts:
#   sample x family -> count, normalized abundances, stand_type, origin/compound category.
# Output: data/cazy_long.rds, reused by every other script.

library(tidyverse)
source("R/00_config.R")

mat <- read_tsv(PATH_CAZY_MATRIX, show_col_types = FALSE)

cazy_long <- mat %>%
  pivot_longer(-family, names_to = "sample", values_to = "count")

# --- attach stand_type via stake ID embedded in the sample name ---
stakes <- read_csv(PATH_STAKES, show_col_types = FALSE) %>%
  filter(metagenomics == "yes") %>%
  select(stake, stand_type) %>%
  mutate(stand_type = ifelse(stand_type == "ash or elm", "ash", stand_type))

cazy_long <- cazy_long %>%
  mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
  left_join(stakes, by = "stake")

n_unmatched <- sum(is.na(cazy_long$stand_type))
if (n_unmatched > 0) {
  warning(n_unmatched, " rows did not match a stand_type. Check stake extraction regex against sample names: ",
          paste(unique(cazy_long$sample[is.na(cazy_long$stand_type)]), collapse = ", "))
}

# --- attach origin/compound category using the shared fungal CAZy lookup table ---
# Values are normalised to match the v1 color maps (lowercase compound; "X biomass" origin style).
# One row per base family (subfamilies like AA3_2 stripped to AA3 before dedup).
category_lut <- read_csv(PATH_LOOKUP_CSV_V2, show_col_types = FALSE) %>%
  transmute(
    family = str_remove(family, "_\\d+$"),
    origin = case_when(
      origin == "Plant Biomass"     ~ "Plant biomass",
      origin == "Fungal Biomass"    ~ "Fungal biomass",
      origin == "Bacterial Biomass" ~ "Bacterial biomass",
      TRUE                          ~ "Unclassified/other"
    ),
    compound = tolower(compound)
  ) %>%
  distinct(family, .keep_all = TRUE)

cazy_long <- cazy_long %>%
  mutate(family_base = str_remove(family, "_\\d+$")) %>%
  left_join(category_lut, by = c("family_base" = "family")) %>%
  mutate(
    origin = replace_na(origin, "Unclassified/other"),
    compound = replace_na(compound, "Unclassified/other")
  )

# --- normalized abundance columns ---
summary_stats <- read_tsv(PATH_SUMMARY_STATS, show_col_types = FALSE) %>%
  select(sample, total_read_count)

cazy_long <- cazy_long %>%
  group_by(sample) %>%
  mutate(pct_of_cazy = 100 * count / sum(count)) %>%
  ungroup() %>%
  left_join(summary_stats, by = "sample") %>%
  mutate(pct_of_total_reads = 100 * count / total_read_count)

norm_mat <- read_tsv(PATH_CAZY_MATRIX_NORM, show_col_types = FALSE) %>%
  pivot_longer(-family, names_to = "sample", values_to = "log_genome_equiv_count")

orthodb_v1 <- read_tsv(PATH_ORTHODB_GEQ, show_col_types = FALSE) %>%
  select(sample, orthodb_geo_mean)

cazy_long <- cazy_long %>%
  left_join(norm_mat, by = c("family", "sample")) %>%
  left_join(orthodb_v1, by = "sample") %>%
  mutate(pgc = count / orthodb_geo_mean)

saveRDS(cazy_long, PATH_CAZY_LONG_RDS)

cat("Loaded cazy_long:", nrow(cazy_long), "rows,",
    n_distinct(cazy_long$sample), "samples,",
    n_distinct(cazy_long$family), "families.\n")
cat("Samples with no stand_type match:", n_unmatched, "\n")
print(table(cazy_long %>% distinct(family, family_base, origin, compound) %>% pull(origin)))
