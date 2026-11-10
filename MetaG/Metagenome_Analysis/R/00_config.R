# Config for the metagenome CAZyme analysis (fungal reads mapped to CAZymes).
# Run scripts from MetaG/Metagenome_Analysis/ (or via run_all.R / run_other_analyses.R).
# The earlier assembly-based analysis is archived in Assembly_Analysis_OLD/ with its own config.

NORM_METHOD <- "pgc"   # one of: "raw", "pct_cazy", "pct_total", "log_genome_equiv", "pgc"

DATA_DIR <- "data"

# Paper figures and tables each get their own folder under figures/ (see paper_dir());
# every other analysis writes to figures/Other_Analyses/ through FIG_DIR.
PAPER_DIR <- "figures"
FIG_DIR   <- file.path(PAPER_DIR, "Other_Analyses")
PAPER_FOLDERS <- c(
  fig3a          = "Figure3a_MetagenomeCAZymes_LMs",
  fig3b          = "Figure3b_MetagenomeCAZymes_heatmap",
  sfig3          = "SupplementalFigure3_CazymeDotPlot",
  sfig4          = "SupplementalFigure4_CAZymeStandType",
  spatial_stats  = "SupplementalTableX_CazymeSpatialStats"
)
paper_dir <- function(key) {
  d <- file.path(PAPER_DIR, PAPER_FOLDERS[[key]])
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Project root holding the data/ folder. Set MESOFUN_ROOT to run elsewhere, such as on MSI.
PROJECT_ROOT <- Sys.getenv("MESOFUN_ROOT", "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun_new/MesoFun")

# ── Read-mapping CAZyme matrix ───────────────────────────────────────────────
PATH_CAZY_MATRIX      <- file.path(DATA_DIR, "cazy_readmap_fungi_matrix.tsv")
PATH_CAZY_MATRIX_NORM <- file.path(DATA_DIR, "cazy_readmap_fungi_matrix_normalized_orthodb.tsv")

# ── Shared data files ────────────────────────────────────────────────────────
PATH_ORTHODB_GEQ   <- file.path(DATA_DIR, "orthodb_genome_equivalents.tsv")
PATH_STAKES        <- file.path(PROJECT_ROOT, "data/stakes/stakes.csv")
PATH_SUMMARY_STATS <- file.path(DATA_DIR, "summary_stats.tsv")   # not used by v2 scripts
PATH_CATEGORY_LUT  <- file.path(DATA_DIR, "cazy_category_lookup.csv")

# ── Cached long-format tables (written by 01_ and 09_ then read by figure scripts) ──
PATH_CAZY_LONG_RDS    <- file.path(DATA_DIR, "cazy_long.rds")
PATH_CAZY_LONG_V2_RDS <- file.path(DATA_DIR, "cazy_long_v2.rds")

# ── Project-level data (under PROJECT_ROOT/data) ────────────────────────────
PATH_STAKE_DATA    <- file.path(PROJECT_ROOT, "data/stake_data.RData")
PATH_ITS_QPCR      <- file.path(PROJECT_ROOT, "data/MesoFun_ITS_qPCR.csv")
PATH_ITS_CLEAN     <- file.path(PROJECT_ROOT, "data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_clean.csv")
PATH_LOOKUP_CSV_V2 <- file.path(DATA_DIR, "Cazy_lookup_table_fungi.csv")

# ── CAZyme substrate scope ───────────────────────────────────────────────────
# ANALYSIS DECISION: all plant substrates are analyzed, including cutin, pectin, and
# arabanin (CAZY_RESTRICT_PLANT_SUBSTRATES = FALSE).
# Set it to TRUE to limit plant CAZymes to CAZY_PLANT_SUBSTRATES_KEEP everywhere except
# Total CAZy, which always counts every family (see read_total_cazy_pgc).
# Lookup table mapping decisions, made in Cazy_lookup_table_fungi.csv itself:
#   GH3 maps only to Cellulose (its Cellobiose and Xylobiose rows were removed).
#   GH15 has no lookup row, so it is treated as an unannotated family.
#   AA11 maps only to Chitin (its Cellulose row was removed).
# After changing it, re-run data_prep/01_load_data.R and 09_load_data_v2.R to rebuild the cached
# .rds tables, and build_cazy_ratios.R to rebuild the fungal:bacterial ratio tables.
CAZY_RESTRICT_PLANT_SUBSTRATES <- FALSE
CAZY_PLANT_SUBSTRATES_KEEP     <- c("Cellulose", "Hemicellulose", "Lignin")

# All scripts read the lookup table and count matrices through these two functions,
# so the scope above applies everywhere.
read_cazy_lookup <- function() {
  lookup <- read.csv(PATH_LOOKUP_CSV_V2, check.names = FALSE)
  if (!CAZY_RESTRICT_PLANT_SUBSTRATES) return(lookup)
  lookup[!(lookup$origin == "Plant Biomass" & !lookup$compound %in% CAZY_PLANT_SUBSTRATES_KEEP), ]
}

# Drops a matrix row only when none of its base family's lookup rows are in scope.
read_cazy_matrix <- function(path) {
  mat <- read.delim(path, check.names = FALSE)
  base_family <- function(x) sub("_[0-9]+$", "", x)
  all_bases   <- base_family(read.csv(PATH_LOOKUP_CSV_V2, check.names = FALSE)$family)
  excluded    <- setdiff(all_bases, base_family(read_cazy_lookup()$family))
  mat[!base_family(mat$family) %in% excluded, c("family", analysis_samples(names(mat)))]
}

# Total CAZy per sample in pseudo-genome counts, from every family in the unfiltered matrix.
read_total_cazy_pgc <- function() {
  mat     <- read.delim(PATH_CAZY_MATRIX, check.names = FALSE)
  counts  <- colSums(mat[, analysis_samples(names(mat))])
  orthodb <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE)
  data.frame(sample = names(counts),
             pgc    = unname(counts) / orthodb$orthodb_geo_mean[match(names(counts), orthodb$sample)])
}

# The stakes in the analysis: metagenomics stakes assigned to a stand.
read_stakes <- function() {
  stakes <- read.csv(PATH_STAKES, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  stakes[stakes$metagenomics %in% "yes" & stakes$stand_type %in% STAND_ORDER,
         c("stake", "stand_type")]
}

# Stake-level soil, plant, and fungal covariates for the stakes in the analysis.
read_stake_data <- function() {
  stake_data <- as.data.frame(readRDS(PATH_STAKE_DATA))
  stake_data$stand_type <- as.character(stake_data$stand_type)
  stake_data[stake_data$stake %in% read_stakes()$stake, ]
}

# Sample columns (named like GEO-00-06_S1) belonging to the stakes in the analysis.
analysis_samples <- function(samples) {
  samples[sub(".*?([0-9]{2}-[0-9]{2}).*", "\\1", samples) %in% read_stakes()$stake]
}

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Stand colors and order ───────────────────────────────────────────────────
STAND_COLORS <- c(
  "pine"      = "#ddcc77ff",
  "oak"       = "#aa4499ff",
  "maple_oak" = "#332288ff"
)

# Stand definitions come from data/stakes/stakes.csv (revised in commit 0bcb629 to reflect
# woody genus composition): 24 metagenomics stakes, 8 per stand. Metagenomics stakes without
# a stand, including all former ash stakes, are excluded from every analysis.
STAND_ORDER <- c("pine", "oak", "maple_oak")

# Display labels for stand_type, used only where text is rendered (legends, axis
# labels, row/group titles). The underlying "pine"/"oak"/"maple_oak" values
# (join keys, STAND_COLORS, STAND_ORDER) are untouched — index with
# STAND_LABELS[stand_order] wherever stand names are drawn as text.
STAND_LABELS <- c("pine" = "Pine", "oak" = "Oak", "maple_oak" = "Maple-oak")

# ── Origin / compound / class colors ────────────────────────────────────────
ORIGIN_COLORS <- c(
  "Plant biomass"       = "#8ac926",
  "Fungal biomass"      = "#7678ed",
  "Bacterial biomass"   = "#f46036",
  "Unclassified/other"  = "gray70"
)

COMPOUND_COLORS <- c(
  "cellulose"          = "#1b9e77",
  "hemicellulose"      = "#66c2a5",
  "lignin"             = "#a6d854",
  "chitin"             = "#7570b3",
  "glucans"            = "#e7298a",
  "peptidoglycan"      = "#e6ab02",
  "Unclassified/other" = "gray70"
)

CLASS_COLORS <- c(
  "GH"  = "#1f78b4",
  "AA"  = "#33a02c",
  "CE"  = "#ff7f00",
  "PL"  = "#6a3d9a",
  "CBM" = "#b15928",
  "GT"  = "#a6cee3"
)

ORIGIN_COLORS_V2 <- c(
  "Plant Biomass"      = "#8ac926",
  "Fungal Biomass"     = "#7678ed",
  "Bacterial Biomass"  = "#f46036",
  "Unknown"            = "gray50",
  "Unclassified/other" = "gray70"
)

SUBSTRATE_COLORS_V2 <- c(
  "Cellulose"          = "#1b9e77",
  "Hemicellulose"      = "#66c2a5",
  "Lignin"             = "#a6d854",
  "Chitin"             = "#7570b3",
  "Glucans"            = "#e7298a",
  "Peptidoglycan"      = "#e6ab02",
  "Other"              = "#999999",
  "Unclassified/other" = "gray70"
)

# ── Plotting defaults ────────────────────────────────────────────────────────
plot_resolution <- 600

# ── Abundance column / label helpers ────────────────────────────────────────
abundance_col <- function(method = NORM_METHOD) {
  switch(method,
    raw              = "count",
    pct_cazy         = "pct_of_cazy",
    pct_total        = "pct_of_total_reads",
    log_genome_equiv = "log_genome_equiv_count",
    pgc              = "pgc",
    stop("Unknown NORM_METHOD: ", method)
  )
}

abundance_label <- function(method = NORM_METHOD) {
  switch(method,
    raw              = "Raw read-pair count",
    pct_cazy         = "% of total CAZyme reads",
    pct_total        = "% of total annotated reads",
    log_genome_equiv = "log(reads / genome equiv.)",
    pgc              = "Pseudo-genome counts",
    stop("Unknown NORM_METHOD: ", method)
  )
}
