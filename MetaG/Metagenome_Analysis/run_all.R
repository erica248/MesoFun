# Build the paper's metagenome CAZyme figures and tables.
#
# Usage, from MetaG/Metagenome_Analysis/:
#   Rscript run_all.R
#
# Each output goes to its own folder under figures/, with its supporting statistics:
#   Figure3a_MetagenomeCAZymes_LMs/           17_model_comparison_table.R
#   Figure3b_MetagenomeCAZymes_heatmap/       14_gene_covariate_heatmap.R
#   SupplementalFigure3_CazymeDotPlot/        19_cazyme_dotplot.R
#   SupplementalFigure4_CAZymeStandType/      10_figure1_panels.R (a-g), 12b_nmds_annotated.R (h)
#   SupplementalTableX_CazymeSpatialStats/    17_spatial_sensitivity.R, 17_spatial_permanova.R
#                                             (+ 17_spatial_permanova_xlsx.py)
# Every other analysis is built by run_other_analyses.R into figures/Other_Analyses/.

SCRIPTS <- "R"

run_script <- function(name) {
  message("\n── ", name, " ──────────────────────────────────────────")
  source(file.path(SCRIPTS, name), local = FALSE)
  invisible(NULL)
}

# ── 1. Data prep (writes the .rds caches in data/) ───────────────────────────
run_script("01_load_data.R")
run_script("09_load_data_v2.R")

# ── 2. Paper figures and tables ──────────────────────────────────────────────
run_script("17_model_comparison_table.R")     # Figure 3a
run_script("14_gene_covariate_heatmap.R")     # Figure 3b
run_script("19_cazyme_dotplot.R")             # Supplemental Figure 3
run_script("10_figure1_panels.R")             # Supplemental Figure 4 a-g
run_script("12b_nmds_annotated.R")            # Supplemental Figure 4 h
run_script("17_spatial_sensitivity.R")        # Supplemental Table X: checks on the Figure 3a models
run_script("17_spatial_permanova.R")          # Supplemental Table X: stand-based PERMANOVA

# Excel summary of the PERMANOVA results (needs Python with pandas and openpyxl).
status <- system2("python3", file.path(SCRIPTS, "17_spatial_permanova_xlsx.py"))
if (status != 0) warning("PERMANOVA Excel summary was not written (python3, pandas, openpyxl needed)")

message("\n── Done. Paper outputs written to: ", normalizePath(PAPER_DIR), " ──")
