# Build the fungal:bacterial CAZyme read-mapping ratio tables in data/cazy_ratios/,
# read by scatter_fb_ratio_am.R and scatter_fb_ratio_crossbar.R.
# log_ratio = log((n_fungi + 1) / (n_bacteria + 1)), natural log.
#
# Family scope follows the CAZyme substrate scope in 00_config.R. ratio_overall includes
# all in-scope families, annotated or not. Subfamilies are collapsed to their base family
# (GH5_12 -> GH5) before matching the lookup, as in 09_load_data_v2.R, and n_families counts
# base families. A multi-mapped family counts once in each substrate and origin it maps to.
# Run from the CAZy_readMapping_data/ working directory.

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(data.table)
})
source("R/00_config.R")

RATIO_DIR <- file.path(DATA_DIR, "cazy_ratios")

log_ratio <- function(n_fungi, n_bacteria) log((n_fungi + 1) / (n_bacteria + 1))

base_family <- function(x) sub("_[0-9]+$", "", x)

# Fungal and bacterial matrices hold different family sets; absent means zero reads.
count_long <- function(path, value_col) {
  read_cazy_matrix(path) %>%
    pivot_longer(-family, names_to = "sample", values_to = value_col)
}

stakes <- read.csv(PATH_STAKES) %>%
  filter(metagenomics == "yes") %>%
  select(stake, stand_type)

counts <- full_join(count_long(file.path(DATA_DIR, "cazy_readmap_fungi_matrix.tsv"), "n_fungi"),
                    count_long(file.path(DATA_DIR, "cazy_readmap_bacteria_matrix.tsv"), "n_bacteria"),
                    by = c("family", "sample")) %>%
  mutate(family     = base_family(family),
         n_fungi    = replace_na(n_fungi, 0L),
         n_bacteria = replace_na(n_bacteria, 0L),
         stake      = regmatches(sample, regexpr("[0-9]{2}-[0-9]{2}", sample))) %>%
  left_join(stakes, by = "stake") %>%
  select(-stake) %>%
  group_by(family, sample, stand_type) %>%
  summarise(n_fungi = sum(n_fungi), n_bacteria = sum(n_bacteria), .groups = "drop")

if (anyNA(counts$stand_type)) stop("Samples without a stand_type in ", PATH_STAKES)

lookup <- read_cazy_lookup() %>%
  mutate(family = base_family(family)) %>%
  rename(substrate = compound, decay_signal = decay_type_signal)

ratio_by_group <- function(group_col) {
  lookup %>%
    distinct(family, .data[[group_col]]) %>%
    inner_join(counts, by = "family", relationship = "many-to-many") %>%
    group_by(sample, stand_type, .data[[group_col]]) %>%
    summarise(n_fungi    = sum(n_fungi),
              n_bacteria = sum(n_bacteria),
              n_families = n_distinct(family),
              .groups    = "drop") %>%
    mutate(log_ratio = log_ratio(n_fungi, n_bacteria)) %>%
    arrange(.data[[group_col]], sample)
}

# One row per group, with n and median per stand type. wilcox_p is kept as NA for
# compatibility with the earlier tables, which did not fill it.
summarise_groups <- function(ratio_df, group_col) {
  ratio_df %>%
    group_by(group = .data[[group_col]], stand_type) %>%
    summarise(n = n(), median = median(log_ratio), .groups = "drop") %>%
    arrange(stand_type) %>%
    pivot_wider(names_from = stand_type, values_from = c(n, median), names_vary = "slowest") %>%
    mutate(wilcox_p = NA_real_) %>%
    arrange(group)
}

# The family table has one row per family, using its first lookup row for annotation.
by_family <- counts %>%
  left_join(distinct(lookup, family, .keep_all = TRUE) %>% select(family, substrate, origin, decay_signal),
            by = "family") %>%
  mutate(log_ratio = log_ratio(n_fungi, n_bacteria)) %>%
  select(family, substrate, origin, decay_signal, sample, stand_type, n_fungi, n_bacteria, log_ratio) %>%
  arrange(sample, family)

overall <- counts %>%
  group_by(sample, stand_type) %>%
  summarise(n_fungi = sum(n_fungi), n_bacteria = sum(n_bacteria), .groups = "drop") %>%
  mutate(log_ratio = log_ratio(n_fungi, n_bacteria)) %>%
  arrange(sample)

summary_overall <- overall %>%
  group_by(stand_type) %>%
  summarise(n = n(), median = median(log_ratio), mean = mean(log_ratio), sd = sd(log_ratio)) %>%
  arrange(stand_type)

by_substrate      <- ratio_by_group("substrate")
by_origin         <- ratio_by_group("origin")
summary_substrate <- summarise_groups(by_substrate, "substrate")
summary_origin    <- summarise_groups(by_origin, "origin")

tables <- list(ratio_overall              = overall,
               ratio_summary_overall      = summary_overall,
               ratio_by_family            = by_family,
               ratio_by_substrate         = by_substrate,
               ratio_summary_by_substrate = summary_substrate,
               ratio_by_origin            = by_origin,
               ratio_summary_by_origin    = summary_origin)

dir.create(RATIO_DIR, showWarnings = FALSE)
for (nm in names(tables)) {
  fwrite(tables[[nm]], file.path(RATIO_DIR, paste0(nm, ".tsv")), sep = "\t", na = "NA", quote = FALSE)
}

overall           <- as.data.table(overall)
summary_overall   <- as.data.table(summary_overall)
by_family         <- as.data.table(by_family)
by_substrate      <- as.data.table(by_substrate)
summary_substrate <- as.data.table(summary_substrate)
by_origin         <- as.data.table(by_origin)
summary_origin    <- as.data.table(summary_origin)
save(overall, summary_overall, by_family, by_substrate, summary_substrate, by_origin, summary_origin,
     file = file.path(RATIO_DIR, "cazy_ratios.RData"))

cat("Ratio tables saved to", RATIO_DIR, ":", n_distinct(by_family$family), "families,",
    n_distinct(by_family$sample), "samples\n")
