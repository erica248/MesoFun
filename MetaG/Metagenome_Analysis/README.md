# Metagenome CAZyme analysis

CAZyme (carbohydrate-active enzyme) gene abundance in the MesoFun soil metagenomes, from fungal
reads mapped to CAZyme families, compared across stand types and related to soil, fungal and
tree variables (24 stakes in pine, oak and maple-oak stands).

## Running

From this folder (`MetaG/Metagenome_Analysis/`):

    Rscript run_all.R              # data prep, then every paper figure and table
    Rscript run_other_analyses.R   # exploratory analyses (after run_all.R)

Settings and shared functions are in `R/00_config.R` and `R/utils_*.R`. Data outside this folder is read from the
project root (`PROJECT_ROOT`, the repository folder; set the `MESOFUN_ROOT` environment variable
to run from elsewhere).

## Paper outputs (`figures/`)

| Folder | Script | Contents |
|---|---|---|
| `Figure3a_MetagenomeCAZymes_LMs/` | `Figure3a_model_comparison_table.R` | Model comparison table (abiotic, fungal and AM basal area predictors) for 10 CAZyme categories |
| `Figure3b_MetagenomeCAZymes_heatmap/` | `Figure3b_gene_covariate_heatmap.R` | Spearman correlations of CAZyme families with abiotic, fungal ITS and mesophication predictors |
| `SupplementalFigure3_CazymeDotPlot/` | `SupplementalFigure3_cazyme_dotplot.R` | Mean genes per genome of each CAZyme family by stand type |
| `SupplementalFigure4_CAZymeStandType/` | `SupplementalFigure4_abcdefg_standtype_panels.R` (a-g), `SupplementalFigure4_h_nmds.R` (h) | CAZyme genes per genome by origin and substrate across stand types, and NMDS of family composition; see the folder's README |
| `SupplementalTableX_CazymeSpatialStats/` | `SupplementalTableX_spatial_stats.R`, `SupplementalTableX_spatial_stats_xlsx.py` | Spatial autocorrelation (Moran's I, Mantel) and predictor effects with stand held constant (partial dbRDA); see the folder's README |

Each folder holds the figure or table together with its supporting statistics. The scripts are
organized the same way: `R/<folder>/` builds `figures/<folder>/`.

## Other analyses (`figures/Other_Analyses/`)

Exploratory figures not in the paper, built by the scripts in the matching `R/Other_Analyses/<folder>/`: composition and
category abundance (02, 03), family richness (10b), complex heatmap with MaAsLin3 (11), NMDS (12),
pH, tree and interaction plots (13, 15, 16), species basal-area model table (17), lignin and
response prediction plots (17b, 17c), UpSet plot (18), annotated dot plot (19b), TITAN indicator
taxa for AM stem density and AM basal area with guild, indicator-figure and CAZyme follow-ups
(21), and scatter plots of CAZyme abundance and fungal:bacterial ratios.

## Data (`data/`)

- `cazy_readmap_*` — CAZyme read-mapping count matrices (fungal, bacterial, combined) and summaries.
- `orthodb_genome_equivalents.tsv` — genome equivalents used to normalize counts (genes per genome).
- `Cazy_lookup_table_fungi.csv`, `cazy_category_lookup.csv` — CAZyme family to substrate and origin.
- `cazy_long.rds`, `cazy_long_v2.rds` — cached long tables written by `R/data_prep/01_load_data.R` and `09_load_data_v2.R`.
- `cazy_ratios/` — fungal:bacterial ratio tables from `R/data_prep/build_cazy_ratios.R`.
- `maaslin3_output/` — MaAsLin3 results from `11_figure2_complexheatmap.R`.
- `titan_*.rds` — cached TITAN results from `R/Other_Analyses/21/21_titan.R`.

Stake metadata, soil chemistry, ITS data and stand definitions are read from the project-level
`data/` folder (`data/stakes/stakes.csv`, `data/stake_data.RData`, ...).

## Assembly_Analysis_OLD/

The earlier assembly-based CAZyme analysis (data, figures and its config), kept for reference.
It is not run by either pipeline; `scatter_correlations.R` reads its per-sample summary
statistics.
