# CAZyme Analysis (ARCHIVED: assembly-based)

> Archived. This is the earlier assembly-based analysis, superseded by the read-mapping analysis
> in `MetaG/Metagenome_Analysis/`. Its data, figures and config (`00_config_assembly.R`) are kept
> for reference and are not run by the current pipeline; script references below are to the
> versions of that time. `data/stakes.csv` here links to a file in the old project folder and no
> longer resolves.

Exploratory analysis of CAZyme (Carbohydrate-Active enZyme) annotations from the MesoFun
soil metagenomes, focused on enzymatic activities involved in plant/fungal/bacterial
biomass degradation, compared across forest stand types (ash/elm, oak, pine, mixed).

## Inputs (`data/`)

- `cazy_count_matrix.tsv` — CAZy family x sample raw read-pair counts (symlinked from
  `../Metagenome_Annotation/integrated_finalAnnotations/`).
- `stakes.csv` — sample/plot metadata, including `stand_type` (symlinked from
  `MesoFun/stakes.csv`).
- `summary_stats.tsv` — per-sample total read counts, used for "% of total reads"
  normalization (symlinked).
- `gene_annotations.tsv` — gene-level annotation table, kept for future taxonomic
  drill-down of CAZymes (symlinked, not used yet).
- `cazy_category_lookup.csv` — hardcoded mapping of CAZy family -> compound -> origin,
  transcribed from Table 1 of "Metagenomics and stable isotope probing reveal the
  complementary contribution of fungal and bacterial communities in the recycling of
  dead biomass in forest soil." Covers cellulose/hemicellulose/lignin (plant biomass),
  chitin/glucans (fungal biomass), and peptidoglycan (bacterial biomass) degrading
  families. Families in the data but not in this table are labeled
  "Unclassified/other" rather than dropped. Used by scripts 01-08 ("v1" pipeline).
- External xlsx lookup (not copied into `data/` — read directly from
  `/Users/peterfalb/Documents/Research/Kennedy/Databases/Metagenomics/Cazy_lookup_table_fungi.xlsx`,
  path in `PATH_LOOKUP_XLSX_V2`): a richer table with finer-grained substrates
  (Cellulose, Hemicellulose, Lignin, Chitin, Glucans, Peptidoglycan, plus sparse ones
  pooled into "Other"), a white-rot marker (`Decay_type_signal`), and some families
  intentionally mapped to *multiple* origin/substrate combinations (multifunctional
  enzymes, e.g. `AA9` is both Plant/Cellulose and Plant/Lignin). Used by scripts 09-11
  ("v2" pipeline, Figures 1 & 2). Only ~51 of 97 lookup rows match families actually
  present in our data — the rest (including non-CAZy entries like `MnP`/`LiP`/`DyPrx`)
  simply don't join, which is expected.

## Running

**v1 pipeline** (exploratory analysis, `pct_cazy`-normalized, all 4 stand types):

```
Rscript R/01_load_data.R          # builds data/cazy_long.rds (used by everything below)
Rscript R/02_composition.R        # overall CAZy class composition
Rscript R/03_category_abundance.R # biomass-degradation family/compound/origin abundance
Rscript R/04_diversity.R          # alpha diversity + NMDS, overall and within-category
Rscript R/05_differential.R       # DESeq2 pairwise contrasts + PERMANOVA + heatmap
Rscript R/06_gene_heatmap.R       # individual-family abundance heatmap, by stand type
Rscript R/07_broad_cazyme_stats.R    # all CAZy families with >=20 total hits: KW + Dunn/CLD + ZINB sensitivity check
Rscript R/08_broad_cazyme_heatmap.R  # publication-style heatmap of that broad screen, with significance letters
```

**v2 pipeline** (final Figures 1 & 2, raw counts, new lookup table, pine/oak/mixed
only — ash/elm excluded):

```
Rscript R/09_load_data_v2.R           # builds data/cazy_long_v2.rds
Rscript R/10_figure1_panels.R         # Figure 1: paneled bar plot by origin x substrate
Rscript R/11_figure2_complexheatmap.R # Figure 2: ComplexHeatmap, all families x samples
```

`05_differential.R` requires DESeq2 (installed via `BiocManager::install("DESeq2")`).
`07_broad_cazyme_stats.R` requires `multcompView` and `glmmTMB`.
`10_figure1_panels.R` additionally requires `emmeans`. `11_figure2_complexheatmap.R`
requires `ComplexHeatmap` and `circlize`. `09_load_data_v2.R` requires `readxl`.
All base-R plotting (02-08, 10) uses `R/utils_base_plots.R`; significance testing
(07, 10) uses `R/utils_stats.R`.

## Plotting conventions (`R/utils_base_plots.R`)

All figures use base R graphics with a minimal theme: no gridlines, axis lines only
(`bty = "l"`), no boxed border. Shared helpers:

- `minimal_par()` — applies the theme via `par()`.
- `open_png()` — opens a PNG device sized in inches so bumping `plot_resolution` in
  `00_config.R` doesn't distort text/line size relative to the canvas (fixed-pixel
  width/height + higher `res` would make text balloon — `res` scales points-to-pixels).
- `box_panel()` — boxplot + jittered points for one stand-type comparison, with
  manually rotated x labels (avoids clipping in narrow multi-panel layouts).
- `mean_crossbar_panel()` — a thick crossbar at the group mean (not a bar from zero —
  like ggplot2's `stat_summary(fun = mean, geom = "crossbar")`) + jittered raw points
  + optional significance letters above each group; used by `10_figure1_panels.R`.
- `draw_ellipse()` — 95%-normal confidence ellipse for NMDS scatter plots.
- `base_annotated_heatmap()` — manually-ordered heatmap (no clustering/dendrograms)
  with row annotation strips, optional per-cell text labels (`cell_labels`, e.g.
  significance letters, with automatic black/white text contrast), and legends. Used
  by `06_gene_heatmap.R` and `08_broad_cazyme_heatmap.R`.
- `R/utils_stats.R` — `glmm_nb_cld()`: zero-inflated negative binomial GLM
  (`glmmTMB`) + Tukey-adjusted pairwise post-hoc (`emmeans`), converted to a compact
  letter display via `multcompView`. Used by `10_figure1_panels.R`. (`07_broad_cazyme_stats.R`
  uses its own inline rank-based Kruskal-Wallis + Dunn approach — see that script's notes.)

Known gotcha: `minimal_par()` sets `las = 1` (horizontal axis labels), which also
forces `mtext()` side-2/4 labels horizontal — pass `las = 0` explicitly to any
`mtext()` call that needs a vertical axis title, or the text overflows off-canvas.

## Normalization toggle

`R/00_config.R` defines `NORM_METHOD`, sourced by every script:

- `"raw"` — unnormalized read-pair counts.
- `"pct_cazy"` (default) — % of a sample's total high-confidence CAZyme reads.
- `"pct_total"` — % of a sample's total annotated reads (`summary_stats.tsv`).

Change the value in `00_config.R` and re-run scripts 02-03 to switch. Diversity indices
in `04_diversity.R` always use raw counts since Shannon/Simpson are scale-invariant.

## Color palettes (`R/00_config.R`)

Fixed color mappings used consistently across every figure:

- `STAND_COLORS` — ash or elm = `dodgerblue3`, pine = `firebrick3`, oak = `darkorange2`,
  mixed = `darkolivegreen4`. `STAND_ORDER` fixes display order (pine, oak, mixed, ash
  or elm — roughly the mesophication gradient).
- `ORIGIN_COLORS` — Plant/Fungal/Bacterial biomass (v1 lookup, lowercase labels).
- `COMPOUND_COLORS` — cellulose, hemicellulose, lignin, chitin, glucans, peptidoglycan
  (v1 lookup).
- `CLASS_COLORS` — CAZy class prefixes (GH, AA, CE, PL, CBM, GT).
- `ORIGIN_COLORS_V2` / `SUBSTRATE_COLORS_V2` — same idea for the v2 (new xlsx) lookup;
  kept separate because the v2 origin labels are capitalized differently
  (`"Plant Biomass"` vs `"Plant biomass"`) and the substrate list is more granular.
  `STAND_ORDER_V2` is `STAND_ORDER` minus ash/elm, used by the v2 pipeline.

## Outputs (`figures/`)

- `02_*` — CAZy class (GH/AA/CE/PL/CBM/GT) composition by sample and stand type, top
  families overall and per stand type.
- `03_*` — biomass-degradation families faceted by origin x compound, compound-level
  and origin-level abundance boxplots by stand type, and the unclassified/other residual.
- `04_*` — Shannon diversity overall and within each compound category (with
  Kruskal-Wallis p-values in `04_diversity_kruskal_pvalues.csv`), plus NMDS ordinations
  (all families, and biomass-degradation families only).
- `05_*` — DESeq2 pairwise stand-type contrasts for all CAZy families
  (`05_deseq2_pairwise_results.csv`), a global PERMANOVA test
  (`05_permanova_results.txt`), and a heatmap of the top differential families
  (rows annotated by origin/compound, columns annotated by stand_type, row z-scored;
  `05_top_differential_heatmap.png`).
- `06_gene_abundance_heatmap.png` — mean abundance of every biomass-degradation CAZy
  family by stand type, rows manually grouped (not clustered) by origin then compound.
- `07_broad_cazyme_results.csv` — every CAZy family with >=20 total raw hits (96 of
  125), Kruskal-Wallis p/padj, compact-letter-display columns (`letter_<stand>`,
  populated only where significant), and the ZINB sensitivity check (`zinb_p`,
  `zinb_converged`, `zinb_agrees`).
- `08_broad_cazyme_heatmap.png` — all 96 of those families, grouped by CAZy class
  (not origin/compound), with origin/compound as secondary annotation strips and
  significance letters overlaid on cells.
- `10_figure1_panels.png` — **Figure 1**: 3 rows (Plant/Fungal/Bacterial biomass) x
  that origin's substrate columns + a gap + an "All `<origin>`" summary column. Each
  panel: a crossbar at the group mean raw count (pine/oak/mixed only — not a bar from
  zero, like ggplot2's `stat_summary(fun = mean, geom = "crossbar")`), jittered raw
  points, and significance letters from a parametric model (see below).
- `11_figure2_complexheatmap.png` — **Figure 2**: `ComplexHeatmap` of the 33
  (of 72 >=20-hit) families that have a known, named-origin annotation (origin =
  "Unknown", e.g. `GH15`, is also excluded — only Plant/Fungal/Bacterial biomass are
  plotted) — pine/oak/mixed samples only. `log1p(count)` color scale. Bordered
  `row_split` boxes are origin only; substrate is grouped *within* each origin box
  via fixed row order, with a dotted gray divider line (via `decorate_heatmap_body()`)
  between substrate sub-groups instead of a separate bordered box. `column_split` by
  stand type gives 3 bordered column boxes with large, bold "pine"/"oak"/"mixed"
  titles (these are ComplexHeatmap's auto-generated per-slice titles — setting a
  custom `column_title` on the `Heatmap()` object itself would silently replace them
  with one combined title instead; the overall figure title is added separately via
  `draw(ht, column_title = ...)`). Row-block titles ("Plant Biomass" etc.) are
  horizontal (`row_title_rot = 0`), not the default vertical, since the Bacterial
  Biomass block is only 2 rows tall — far too short for vertical text to fit without
  overflowing into the neighboring block. No clustering anywhere — row order is
  origin -> substrate -> family, column order is stand_type -> sample, both fully
  manual (`cluster_rows = cluster_columns = FALSE`). A third row annotation track,
  "White Rot", shows a dark grey dot (not a filled color block) on families
  associated with white-rot fungi (`Decay_type_signal` = `white_rot` or `both` on
  *any* of that family's lookup rows, not just the primary mapping used for the
  Origin/Substrate annotation) — 5 of 33 plotted families. Custom point-type legend
  ("White-rot associated") since the default color-mapped legend logic doesn't apply
  to a blank-background/point-overlay track.

## Broad CAZyme screen notes (`07_broad_cazyme_stats.R`)

- After BH correction across all 96 tested families, **nothing survives at padj<0.05**
  (min padj ≈ 0.11) — a real consequence of ~9-10 samples/group and 96 simultaneous
  tests, not a bug. Significance letters on `08_broad_cazyme_heatmap.png` and the
  `significant_kw` column use the **uncorrected** p<0.05 threshold instead, with BH
  padj always reported alongside in the CSV so this is never hidden. Treat these 9
  families as exploratory/candidate hits.
- The zero-inflated negative binomial sensitivity check (glmmTMB, `ziformula = ~1`)
  confirmed 7 of those 9 at p<0.05, which is reassuring — the Kruskal-Wallis calls
  don't look like an artifact of using a rank test on zero-inflated data.
- Some KW-significant families show identical compact letters across all 4 stand
  types (e.g. all "a") — the omnibus test found an overall effect, but no individual
  pairwise comparison survived the post-hoc correction. This is a known limitation of
  compact letter displays with small per-group n, not a contradiction.

## v2 pipeline notes (Figures 1 & 2, scripts 09-11)

- **Multi-mapped families**: some families map to multiple (origin, substrate)
  combinations in the new lookup (e.g. `AA9` -> Plant/Cellulose AND Plant/Lignin).
  `09_load_data_v2.R`'s join intentionally expands these into multiple tagged rows, so
  Figure 1 counts a multifunctional family in every relevant substrate panel. The "All
  `<origin>`" summary column instead sums each *distinct* family once (dedup before
  summing), so it isn't inflated by that multi-mapping.
- **Figure 2 row identity**: one row per family — for multi-mapped families, the
  substrate annotation color uses only the first-listed mapping (a heatmap row can't
  carry two substrate labels). This is specific to Figure 2; Figure 1 stays fully
  multi-mapping-aware.
- **Figure 2 excludes unannotated families entirely** (38 of the 72 >=20-hit families
  have no origin/substrate match in the lookup table) **and families with origin =
  "Unknown"** (e.g. `GH15`, mapped to Starch with no named biomass origin) — 39 of 72
  dropped in total, leaving 33. Not greyed out, just omitted from the figure.
- **Figure 1 significance letters** use a parametric model, not the rank-based
  Kruskal-Wallis approach in scripts 07/08: `glmm_nb_cld()` (`R/utils_stats.R`) fits a
  zero-inflated negative binomial GLM (`glmmTMB`, `nbinom2` + `ziformula = ~1`) per
  panel, then runs Tukey-adjusted pairwise contrasts via `emmeans::pairs()`, converted
  to letters via `multcompView`. Tukey's adjustment already controls the family-wise
  error rate, so there's no separate omnibus-test gate before post-hoc (unlike 07/08's
  KW-then-Dunn approach). Falls back to a non-zero-inflated NB fit if the ZI model
  fails to converge; all panels converged with the full ZI model in the current run.
- **Sparse substrates** (Pectin, Cutin, Cellobiose, Xylobiose, Starch, Arabanin — each
  exactly 1 matching family) are pooled into "Other" per origin in Figure 1, rather
  than each getting a nearly-empty dedicated column.
- **Counts, not relative abundance**: `09_load_data_v2.R` sets `NORM_METHOD <- "raw"`.
  A separate count-normalization step is still in progress; once ready, swap in the
  normalized counts without changing the plotting code in 10/11.
- **Ash/elm excluded** from both Figure 1 and Figure 2 this round (small n, held out
  deliberately) — `STAND_ORDER_V2` is `STAND_ORDER` minus ash/elm.

## Differential abundance notes (`05_differential.R`)

- Families are filtered to those with nonzero counts in >= 3 samples before testing
  (48 of 125 family entries passed in the initial run).
- DESeq2 uses `sfType = "poscounts"` for size factor estimation — the default
  median-ratio estimator fails on these data because every CAZy family has at least
  one zero-count sample (a common sparsity issue with metagenomic count matrices).
- All 6 pairwise stand-type contrasts are tested; results for all families/contrasts
  are in the CSV, with significant (padj < 0.05) hits printed to console.
- PERMANOVA (`adonis2`, Bray-Curtis, 999 permutations) tests the overall stand_type
  effect across all families as a complement to the pairwise DESeq2 contrasts.

## Caveats

- Sample sizes per stand type are small (~9-10), so statistical tests here are
  exploratory, not confirmatory.
- The degradation-family-only NMDS (`04_nmds_degradation_families.png`) had
  near-zero stress in this run — likely too few non-zero families/samples for a
  stable 2D solution; treat that ordination cautiously.
- DESeq2 was run on a small, sparse family-level count matrix (40 samples, 4 groups);
  treat per-family fold changes/p-values as hypothesis-generating, not confirmatory.
