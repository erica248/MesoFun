# Run the full CAZy read-mapping figure pipeline.
#
# Usage (from an R session):
#   setwd("MetaG/CAZy_readMapping_data")   # must be this working directory
#   source("run_all.R")
#
# Or from the shell:
#   cd MetaG/CAZy_readMapping_data
#   Rscript run_all.R
#
# How it works:
#   Each figure script calls source("R/00_config.R") — because the working
#   directory is CAZy_readMapping_data/, R finds the local 00_config.R which
#   points PATH_CAZY_MATRIX at the read-mapping matrix and FIG_DIR at
#   CAZy_readMapping_data/figures/.  utils_base_plots.R and utils_stats.R are
#   symlinked in R/ and resolve transparently.
#
# Prerequisites:
#   - data/cazy_readmapping_count_matrix.tsv exists (update filename in R/00_config.R)
#   - Run 01_load_data.R and 09_load_data_v2.R first (they cache .rds files in data/)

SCRIPTS <- file.path("..", "Metagenome_Analysis", "R")

run_script <- function(name) {
  message("\n── ", name, " ──────────────────────────────────────────")
  source(file.path(SCRIPTS, name), local = FALSE)
  invisible(NULL)
}

# ── 1. Data-prep (must run before figure scripts; writes .rds caches to data/) ──
run_script("01_load_data.R")
run_script("09_load_data_v2.R")
source(file.path("R", "build_cazy_ratios.R"), local = FALSE)   # lives in this pipeline's R/

# ── 2. Figure scripts ────────────────────────────────────────────────────────
run_script("02_composition.R")
run_script("03_category_abundance.R")
run_script("10_figure1_panels.R")
run_script("10b_richness_panels.R")
run_script("11_figure2_complexheatmap.R")
run_script("12_nmds_ordination.R")
run_script("12b_nmds_annotated.R")
run_script("13_ph_scatter_panels.R")
run_script("14_gene_covariate_heatmap.R")
run_script("15_tree_ba_scatter.R")
run_script("16_interaction_plots.R")
run_script("17_model_comparison_table.R")
run_script("17_model_comparison_table_species_ba.R")
run_script("17_spatial_sensitivity.R")
run_script("17_spatial_permanova.R")
run_script("17b_lignin_prediction_plot.R")
run_script("17c_prediction_plots.R")
run_script("composite_ab_17_14.R")   # must run after scripts 14 and 17
run_script("18_upset_top_families.R")
run_script("19_cazyme_dotplot.R")
run_script("19b_cazyme_dotplot_annotated.R")
run_script("scatter_correlations.R")
run_script("scatter_pgc_correlations.R")
run_script("scatter_fb_ratio_am.R")
run_script("scatter_fb_ratio_crossbar.R")

message("\n── Done. Figures written to: ", normalizePath("figures"), " ──")
