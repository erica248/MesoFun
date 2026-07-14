# Shared config sourced by every script in this analysis.
# Flip NORM_METHOD to change how abundance is expressed everywhere downstream.

NORM_METHOD <- "pgc"   # one of: "raw", "pct_cazy", "pct_total", "log_genome_equiv", "pgc"

DATA_DIR    <- "data"
FIG_DIR     <- "figures"

PATH_CAZY_MATRIX      <- file.path(DATA_DIR, "cazy_count_matrix.tsv")
PATH_CAZY_MATRIX_NORM <- file.path(DATA_DIR, "cazy_count_matrix_normalized_orthodb.tsv")
PATH_ORTHODB_GEQ      <- file.path(DATA_DIR, "orthodb_genome_equivalents.tsv")
PATH_STAKES        <- file.path(DATA_DIR, "stakes.csv")
PATH_SUMMARY_STATS <- file.path(DATA_DIR, "summary_stats.tsv")
PATH_CATEGORY_LUT  <- file.path(DATA_DIR, "cazy_category_lookup.csv")
PATH_CAZY_LONG_RDS <- file.path(DATA_DIR, "cazy_long.rds")

dir.create(FIG_DIR, showWarnings = FALSE)

# Standardized stand-type colors, used by every figure that maps fill/color to stand_type.
STAND_COLORS <- c(
  "ash" = "#88cceeff",
  "pine"       = "#ddcc77ff", 
  "oak"        = "#aa4499ff", 
  "mixed"      = "#332288ff"
)

# Order to display stand types in (roughly the pine -> oak -> ash/elm mesophication
# gradient, with mixed placed alongside).
STAND_ORDER <- c("pine", "oak", "mixed", "ash")

# Origin (biomass source) and compound (degradation guild) category colors, used by
# the category-abundance plots and the gene abundance heatmap.
ORIGIN_COLORS <- c(
  "Plant biomass"       = "#8ac926",
  "Fungal biomass"      = "#7678ed",
  "Bacterial biomass"   = "#f46036",
  "Unclassified/other"  = "gray70"
)

COMPOUND_COLORS <- c(
  "cellulose"           = "#1b9e77",
  "hemicellulose"       = "#66c2a5",
  "lignin"              = "#a6d854",
  "chitin"              = "#7570b3",
  "glucans"             = "#e7298a",
  "peptidoglycan"       = "#e6ab02",
  "Unclassified/other"  = "gray70"
)

# CAZy class (prefix-level) colors, used for class-composition plots.
CLASS_COLORS <- c(
  "GH"  = "#1f78b4",
  "AA"  = "#33a02c",
  "CE"  = "#ff7f00",
  "PL"  = "#6a3d9a",
  "CBM" = "#b15928",
  "GT"  = "#a6cee3"
)

# --- "v2" pipeline: richer external CAZy lookup table (Figures 1 & 2) ---
# Kept parallel to (not replacing) the v1 lookup/colors above, since origin label
# capitalization differs ("Plant Biomass" vs "Plant biomass") and v1 scripts 01-08
# keep working unmodified against the old table.
PATH_STAKE_DATA     <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/stake_data.csv"
PATH_ITS_QPCR       <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/MesoFun_ITS_qPCR.csv"
PATH_ITS_CLEAN      <- "/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_clean.csv"
PATH_LOOKUP_XLSX_V2 <- "/Users/peterfalb/Documents/Research/Kennedy/Databases/Metagenomics/Cazy_lookup_table_fungi.xlsx"  # kept for reference; scripts now use PATH_LOOKUP_CSV_V2
PATH_LOOKUP_CSV_V2  <- file.path(DATA_DIR, "Cazy_lookup_table_fungi.csv")
PATH_CAZY_LONG_V2_RDS <- file.path(DATA_DIR, "cazy_long_v2.rds")

# Figures 1 & 2 exclude ash/elm for this round (small n, held out deliberately).
STAND_ORDER_V2 <- c("pine", "oak", "mixed")

ORIGIN_COLORS_V2 <- c(
  "Plant Biomass"      = "#8ac926",
  "Fungal Biomass"     = "#7678ed",
  "Bacterial Biomass"  = "#f46036",
  "Unknown"            = "gray50",
  "Unclassified/other" = "gray70"
)

# Substrate colors, used as the second row-annotation track in Figure 2 and to color
# Figure 1's substrate columns. "Other" pools the substrates with only 1 matching
# family (Pectin, Cutin, Cellobiose, Xylobiose, Starch, Arabanin).
SUBSTRATE_COLORS_V2 <- c(
  "Cellulose"           = "#1b9e77",
  "Hemicellulose"       = "#66c2a5",
  "Lignin"              = "#a6d854",
  "Chitin"              = "#7570b3",
  "Glucans"             = "#e7298a",
  "Peptidoglycan"       = "#e6ab02",
  "Other"               = "#999999",
  "Unclassified/other"  = "gray70"
)

# Plotting resolution
plot_resolution = 600

# Column in cazy_long to use for plotting/stats, given the active NORM_METHOD.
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
