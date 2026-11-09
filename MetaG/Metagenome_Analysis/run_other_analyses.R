# Build the exploratory analyses that are not in the paper, into figures/Other_Analyses/.
#
# Usage, from MetaG/Metagenome_Analysis/ (after run_all.R, which builds the data caches):
#   Rscript run_other_analyses.R
#
# TITAN (21_titan.R) reuses its cached results in data/titan_<gradient>.rds when the inputs and
# settings are unchanged; a fresh run takes about 30 minutes per gradient.

SCRIPTS <- "R"

run_script <- function(name) {
  message("\n── ", name, " ──────────────────────────────────────────")
  source(file.path(SCRIPTS, name), local = FALSE)
  invisible(NULL)
}

run_script("build_cazy_ratios.R")   # fungal:bacterial ratio tables in data/cazy_ratios/

run_script("02_composition.R")
run_script("03_category_abundance.R")
run_script("10b_richness_panels.R")
run_script("11_figure2_complexheatmap.R")
run_script("12_nmds_ordination.R")
run_script("13_ph_scatter_panels.R")
run_script("15_tree_ba_scatter.R")
run_script("16_interaction_plots.R")
run_script("17_model_comparison_table_species_ba.R")
run_script("17b_lignin_prediction_plot.R")
run_script("17c_prediction_plots.R")
run_script("18_upset_top_families.R")
run_script("19b_cazyme_dotplot_annotated.R")
run_script("scatter_correlations.R")
run_script("scatter_pgc_correlations.R")
run_script("scatter_fb_ratio_am.R")
run_script("scatter_fb_ratio_crossbar.R")

# TITAN indicator taxa: both gradients, then the AM basal area follow-ups.
for (gradient in c("am_stems", "am_basal_area")) {
  Sys.setenv(TITAN_GRADIENT = gradient)
  run_script("21_titan.R")
}
run_script("21b_titan_guild_response.R")
run_script("21c_titan_indicator_figure.R")
run_script("21d_titan_negative_cazy_heatmap.R")

message("\n── Done. Outputs written to: ", normalizePath(FIG_DIR), " ──")
