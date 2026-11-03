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

# Display labels for stand_type, used only where text is rendered (legends, axis
# labels, row/group titles). The underlying "pine"/"oak"/"mixed"/"ash" values
# (join keys, STAND_COLORS, STAND_ORDER*) are untouched — index with
# STAND_LABELS[stand_order] wherever stand names are drawn as text.
STAND_LABELS <- c("pine" = "Pine", "oak" = "Oak", "mixed" = "Maple-oak", "ash" = "Ash")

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

# ── CAZyme substrate scope ───────────────────────────────────────────────────
# ANALYSIS DECISION: all plant substrates are analyzed, including cutin, pectin, and
# arabanin (CAZY_RESTRICT_PLANT_SUBSTRATES = FALSE).
# Set it to TRUE to limit plant CAZymes to CAZY_PLANT_SUBSTRATES_KEEP everywhere except
# Total CAZy, which always counts every family (see read_total_cazy_pgc).
# Lookup table mapping decisions, made in Cazy_lookup_table_fungi.csv itself:
#   GH3 maps only to Cellulose (its Cellobiose and Xylobiose rows were removed).
#   GH15 has no lookup row, so it is treated as an unannotated family.
#   AA11 maps only to Chitin (its Cellulose row was removed).
# Keep this block identical in Metagenome_Analysis/R/00_config.R and
# CAZy_readMapping_data/R/00_config.R. After changing it, re-run 01_load_data.R and
# 09_load_data_v2.R to rebuild the cached .rds tables, and CAZy_readMapping_data/R/
# build_cazy_ratios.R to rebuild the fungal:bacterial ratio tables.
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
  mat[!base_family(mat$family) %in% excluded, ]
}

# Total CAZy per sample in pseudo-genome counts, from every family in the unfiltered matrix.
read_total_cazy_pgc <- function() {
  mat     <- read.delim(PATH_CAZY_MATRIX, check.names = FALSE)
  counts  <- colSums(mat[, setdiff(names(mat), "family")])
  orthodb <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE)
  data.frame(sample = names(counts),
             pgc    = unname(counts) / orthodb$orthodb_geo_mean[match(names(counts), orthodb$sample)])
}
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
# Figure 1's substrate columns. "Other" pools the plant substrates without their own
# color (Pectin, Cutin, Arabanin).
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
