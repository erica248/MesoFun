# Supplemental Table X: spatial checks on the CAZyme analyses

Two sets of results, both testing whether spatial non-independence of stakes affects the CAZyme
associations. Rebuilt by `run_all.R` (from `MetaG/Metagenome_Analysis/`).

## `Fig3aModels_*` — checks on the Figure 3a models themselves (`R/SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_sensitivity.R`)

These re-examine the exact linear models in Figure 3a (M3: pH, C:N, ITS copies, ITS richness,
saprotroph relative abundance, AM basal area).

| File | Contents |
|---|---|
| `Fig3aModels_MoransI_residuals.csv` | Moran's I for M3 residuals, responses and predictors (inverse-distance and 50 m weights; Monte Carlo p for residuals) |
| `Fig3aModels_MoransI_power.csv` | Power of Moran's I to detect residual autocorrelation, and OLS false-positive rate for AM basal area, under simulated spatial errors |
| `Fig3aModels_spatial_sensitivity_table.png` / `.html` | AM basal area effect under exponential GLS (estimated and assumed ranges), x + y trend and within-cluster models |
| `Fig3aModels_spatial_sensitivity_all_terms.csv` | Every predictor under every one of those models |
| `Fig3aModels_GLS_model_selection.csv` | M1/M2/M3 selection (dAIC < 2 rule) under OLS and exponential GLS |

## `PERMANOVA_*` — stand-based PERMANOVA (`R/SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_permanova.R`)

The same CAZyme responses and predictors as Figure 3a, plus CAZyme family composition, with the
seven stands (spatial clusters of stakes) as sites: stand alone, stand as a permutation stratum,
and stand entered before the predictors; with Moran's I and Mantel tests on residuals.

| File | Contents |
|---|---|
| `PERMANOVA_results.xlsx` | Supplemental workbook: README (methods), summary, all PERMANOVA terms, residual autocorrelation and stands (`SupplementalTableX_spatial_permanova_xlsx.py`) |
| `PERMANOVA_table.png` / `.html` | Summary table: p-values for each predictor under each model, and residual Moran's I |
| `PERMANOVA_results.csv` | Df, R², pseudo-F and p for every term in every model |
| `PERMANOVA_residual_morans.csv` | Moran's I and Mantel tests on model residuals |
| `PERMANOVA_stands.csv` | Stand membership of each stake |
