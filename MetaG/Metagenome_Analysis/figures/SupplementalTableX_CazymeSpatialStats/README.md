# Supplemental Table X: spatial checks on the CAZyme analyses

Built by `R/SupplementalTableX_CazymeSpatialStats/SupplementalTableX_spatial_stats.R` (run from
`MetaG/Metagenome_Analysis/`, or via `run_all.R`). Two questions:

1. **Are the CAZyme responses spatially autocorrelated?** Moran's I (inverse-distance weights between
   stakes) on each of the 10 Figure 3a CAZyme categories and each predictor; for CAZyme family composition
   (all families, and annotated families only), Moran's I on PCoA axes 1 and 2 and a Mantel test of
   Bray-Curtis vs. geographic distance.
2. **Do the Figure 3a predictor effects hold after controlling for space?** dbRDA of each response on the
   Figure 3a predictors, each predictor tested after all others, without spatial control and with the seven
   stands held constant (partial dbRDA). A parallel
   model uses AM stem density in place of AM basal area (the two are correlated, r = 0.54).

| File | Contents |
|---|---|
| `SupplementalTableX_spatial_table.png` / `.html` | Summary: autocorrelation, predictor p-values with and without stand |
| `SupplementalTableX_spatial_stats.xlsx` | Supplemental workbook: Summary (main results), README (methods), Autocorrelation, dbRDA, Stands (`SupplementalTableX_spatial_stats_xlsx.py`) |
| `spatial_autocorrelation.csv` | Moran's I and Mantel tests |
| `spatial_dbRDA.csv` | Df, F, p and (CAZyme categories) standardized β for every predictor in both models |
| `stands.csv` | Stand (from `data/stakes/stakes.csv`), stand type, coordinates, AM basal area and AM stem density of each stake |
