# Build the paper's metagenome CAZyme figures and tables.
#
# Usage, from MetaG/Metagenome_Analysis/:
#   Rscript run_all.R
#
# Each output goes to its own folder under figures/, with its supporting statistics:
# Scripts are organized the same way: R/<folder>/ builds figures/<folder>/. Data prep is in
# R/data_prep/; R/00_config.R and R/utils_*.R are shared by all scripts.
# Every other analysis is built by run_other_analyses.R into figures/Other_Analyses/.

SCRIPTS <- "R"

run_script <- function(name) {
  message("\n── ", name, " ──────────────────────────────────────────")
  source(file.path(SCRIPTS, name), local = FALSE)
  invisible(NULL)
}

# ── 1. Data prep (writes the .rds caches in data/) ───────────────────────────
run_script("data_prep/01_load_data.R")
run_script("data_prep/09_load_data_v2.R")

# ── 2. Paper figures and tables ──────────────────────────────────────────────
# Figure 3a
run_script("Figure3a_MetagenomeCAZymes_LMs/Figure3a_model_comparison_table.R")
# Figure 3b
run_script("Figure3b_MetagenomeCAZymes_heatmap/Figure3b_gene_covariate_heatmap.R")
# Supplemental Figure 3
run_script("SupplementalFigure3_CazymeDotPlot/SupplementalFigure3_cazyme_dotplot.R")
# Supplemental Figure 4 a-g, then h
run_script("SupplementalFigure4_CAZymeStandType/SupplementalFigure4_abcdefg_standtype_panels.R")
run_script("SupplementalFigure4_CAZymeStandType/SupplementalFigure4_h_nmds.R")
# Supplemental Table X: checks on the Figure 3a models, then stand-based PERMANOVA
run_script("SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_sensitivity.R")
run_script("SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_permanova.R")

# Excel summary of the PERMANOVA results (needs Python with pandas and openpyxl).
status <- system2("python3", file.path(SCRIPTS, "SupplementalTableX_CazymeSpatialStats",
                                       "SupplementalTableX_spatial_permanova_xlsx.py"))
if (status != 0) warning("PERMANOVA Excel summary was not written (python3, pandas, openpyxl needed)")

message("\n── Done. Paper outputs written to: ", normalizePath(PAPER_DIR), " ──")
