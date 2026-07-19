# Config for the CAZy read-mapping pipeline.
# Run scripts from the CAZy_readMapping_data/ working directory (or via run_all.R).
# Identical to Metagenome_Analysis/R/00_config.R except PATH_CAZY_MATRIX and
# PATH_CAZY_MATRIX_NORM point to the read-mapping output table.
#
# !! UPDATE PATH_CAZY_MATRIX below when the new data file arrives. !!

NORM_METHOD <- "pgc"   # one of: "raw", "pct_cazy", "pct_total", "log_genome_equiv", "pgc"

DATA_DIR <- "data"
FIG_DIR  <- "figures"

# ── Read-mapping CAZyme matrix (update filename when data arrives) ──────────
PATH_CAZY_MATRIX      <- file.path(DATA_DIR, "cazy_readmap_fungi_matrix.tsv")
PATH_CAZY_MATRIX_NORM <- file.path(DATA_DIR, "cazy_readmap_fungi_matrix_normalized_orthodb.tsv")

# ── Shared data files (symlinked from Metagenome_Analysis/data/) ────────────
PATH_ORTHODB_GEQ   <- file.path(DATA_DIR, "orthodb_genome_equivalents.tsv")
PATH_STAKES        <- file.path(DATA_DIR, "stakes.csv")
PATH_SUMMARY_STATS <- file.path(DATA_DIR, "summary_stats.tsv")   # not used by v2 scripts
PATH_CATEGORY_LUT  <- file.path(DATA_DIR, "cazy_category_lookup.csv")

# ── Cached long-format tables (written by 01_ and 09_ then read by figure scripts) ──
PATH_CAZY_LONG_RDS    <- file.path(DATA_DIR, "cazy_long.rds")
PATH_CAZY_LONG_V2_RDS <- file.path(DATA_DIR, "cazy_long_v2.rds")

# ── External absolute-path data (same across both pipelines) ────────────────
PATH_STAKE_DATA    <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/stake_data.csv"
PATH_ITS_QPCR      <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/MesoFun_ITS_qPCR.csv"
PATH_ITS_CLEAN     <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_clean.csv"
PATH_LOOKUP_CSV_V2 <- file.path(DATA_DIR, "Cazy_lookup_table_fungi.csv")

dir.create(FIG_DIR, showWarnings = FALSE)

# ── Stand colors and order ───────────────────────────────────────────────────
STAND_COLORS <- c(
  "ash"   = "#88cceeff",
  "pine"  = "#ddcc77ff",
  "oak"   = "#aa4499ff",
  "mixed" = "#332288ff"
)

STAND_ORDER    <- c("pine", "oak", "mixed", "ash")
STAND_ORDER_V2 <- c("pine", "oak", "mixed")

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
