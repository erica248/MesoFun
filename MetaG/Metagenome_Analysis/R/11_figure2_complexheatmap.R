# Figure 2: ComplexHeatmap of CAZy family counts, all pine/oak/mixed samples
# (ash/elm excluded, matching Figure 1). Rows = individual CAZy families (>=20 total
# hits across the included samples, AND with a known origin/substrate annotation --
# unannotated families are dropped entirely, not just greyed out). Columns = samples.
# row_split is single-level (origin only -> 3 bordered boxes: Plant/Fungal/Bacterial
# biomass). Substrate is grouped *within* each origin box via fixed row order (all
# annotated cellulose-active Plant Biomass families contiguous, etc.) rather than a
# separate bordered sub-box. No automatic clustering anywhere (rows or sample
# columns) -- order is entirely manual (origin -> substrate -> family; stand_type ->
# sample). column_split by stand type still gives 3 bordered column boxes. Color
# scale is log1p(raw count) -- still count data, just log-scaled so one high-count
# family doesn't wash out the rest of the heatmap visually.
#
# Row annotations: origin and substrate (two separate color tracks), redundant with
# the split labels but requested explicitly as color-coded edge boxes. Families with
# multiple substrate mappings (see 09_load_data_v2.R) get a single row here -- the
# annotation uses the first-listed (origin, substrate) mapping only, since a heatmap
# row can't carry two substrate labels at once (Figure 1 stays fully multi-mapping
# aware; this is an annotation simplification specific to Figure 2).

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readxl)
  library(ComplexHeatmap)
  library(circlize)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

mat_raw <- read.delim(PATH_CAZY_MATRIX, check.names = FALSE)

stakes <- read.csv(PATH_STAKES) %>% filter(metagenomics == "yes") %>% select(stake, stand_type)

sample_meta <- tibble(sample = setdiff(names(mat_raw), "family")) %>%
  mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
  left_join(stakes, by = "stake") %>%
  filter(stand_type %in% STAND_ORDER_V2) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER_V2)) %>%
  arrange(stand_type, sample)

keep_samples <- sample_meta$sample
cat("Samples included (pine/oak/mixed):", length(keep_samples), "\n")

# --- >=20 total hits filter, computed over the included samples only ---
total_hits <- rowSums(mat_raw[, keep_samples])
keep_families <- mat_raw$family[total_hits >= 20]
cat("Families kept (>=20 hits across included samples):", length(keep_families), "of", nrow(mat_raw), "\n")

mat_filtered <- mat_raw %>% filter(family %in% keep_families)
mat_vals <- as.matrix(mat_filtered[, keep_samples])
rownames(mat_vals) <- mat_filtered$family
mat_log <- log1p(mat_vals)

# --- row metadata: primary (first-listed) origin/substrate mapping per family ---
lookup_raw <- read_excel(PATH_LOOKUP_XLSX_V2)
lookup_primary <- lookup_raw %>%
  transmute(family_base = str_remove(Family, "_[0-9]+$"), origin = Origin, substrate = Substrate) %>%
  arrange(family_base, origin, substrate) %>%
  distinct(family_base, .keep_all = TRUE)

# White-rot association: checked against *all* of a family's lookup rows (not just
# the primary mapping above), since the white-rot signal can be tagged on a
# different substrate/origin row than the one picked as primary.
white_rot_families <- lookup_raw %>%
  transmute(family_base = str_remove(Family, "_[0-9]+$"), decay_type_signal = Decay_type_signal) %>%
  filter(decay_type_signal %in% c("white_rot", "both")) %>%
  distinct(family_base) %>%
  pull(family_base)

row_meta <- tibble(family = rownames(mat_log)) %>%
  mutate(family_base = str_remove(family, "_[0-9]+$")) %>%
  left_join(lookup_primary, by = "family_base") %>%
  mutate(white_rot = family_base %in% white_rot_families)

n_before <- nrow(row_meta)
# drop unannotated families entirely, and "Unknown"-origin families (e.g. GH15) --
# only the 3 named biomass origins are plotted
row_meta <- row_meta %>% filter(!is.na(origin), origin != "Unknown")
cat("Families dropped for lacking an origin/substrate annotation or having origin",
    "= Unknown:", n_before - nrow(row_meta), "of", n_before, "\n")

origin_levels <- intersect(c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass"),
                            unique(row_meta$origin))
substrate_levels <- intersect(names(SUBSTRATE_COLORS_V2), unique(row_meta$substrate))
row_meta <- row_meta %>%
  mutate(
    origin = factor(origin, levels = origin_levels),
    substrate = factor(substrate, levels = substrate_levels)
  ) %>%
  arrange(origin, substrate, family)
mat_log <- mat_log[row_meta$family, , drop = FALSE]

# --- annotations ---
# White Rot: a blank track with a dark grey tick (pch 16) only on families
# associated with white-rot fungi -- not a filled color block like Origin/Substrate.
row_anno <- rowAnnotation(
  Origin = row_meta$origin,
  Substrate = row_meta$substrate,
  `White Rot` = anno_simple(
    rep("none", nrow(row_meta)), col = c(none = "white"),
    pch = ifelse(row_meta$white_rot, 16, NA),
    pt_gp = gpar(col = "gray30", fill = "gray30"), na_col = "white"
  ),
  col = list(Origin = ORIGIN_COLORS_V2[origin_levels], Substrate = SUBSTRATE_COLORS_V2[substrate_levels]),
  annotation_name_gp = gpar(fontsize = 8),
  show_legend = c("Origin" = TRUE, "Substrate" = TRUE, "White Rot" = FALSE)
)

white_rot_legend <- Legend(labels = "White-rot associated", type = "points", pch = 16,
                            legend_gp = gpar(col = "gray30"), title = "")

col_anno <- HeatmapAnnotation(
  StandType = sample_meta$stand_type,
  col = list(StandType = STAND_COLORS[STAND_ORDER_V2]),
  annotation_name_gp = gpar(fontsize = 8)
)

HEATMAP_NAME <- "log1p(count)"
ht <- Heatmap(
  mat_log,
  name = HEATMAP_NAME,
  col = colorRamp2(c(0, max(mat_log)), c("white", "darkblue")),
  row_split = row_meta$origin,
  column_split = sample_meta$stand_type,
  cluster_row_slices = FALSE,
  cluster_column_slices = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 6),
  left_annotation = row_anno,
  top_annotation = col_anno,
  border = TRUE,
  # leaving column_title unset here lets each column_split slice get its own
  # auto-generated title ("pine"/"oak"/"mixed") -- setting a custom column_title on
  # the Heatmap() object itself would replace those with one combined title instead.
  # The overall figure title is added via draw() below, which is independent.
  column_title_gp = gpar(fontsize = 16, fontface = "bold"),  # keep stand-type labels large
  # row_title_rot = 0 (horizontal): Bacterial Biomass has only 2 rows and Fungal
  # Biomass only 4, far too short for the default vertical (90-degree) row title to
  # fit without overflowing into neighboring blocks.
  row_title_rot = 0,
  row_title_gp = gpar(fontsize = 11)
)

# --- dotted lines between substrate sub-groups within each origin row-block ---
# (manual row order is origin -> substrate -> family; this draws a divider after
# every substrate group except the last one in each origin slice, across all 3
# stand-type column slices)
substrate_boundaries <- row_meta %>%
  mutate(row_idx = row_number()) %>%
  group_by(origin) %>%
  group_modify(~ {
    n_total <- nrow(.x)
    counts <- .x %>% count(substrate, .drop = FALSE) %>% filter(n > 0)
    cum <- cumsum(counts$n)
    tibble(boundary_y_npc = 1 - cum[-length(cum)] / n_total)
  }) %>%
  ungroup()

n_rows <- nrow(mat_log)
open_png(file.path(FIG_DIR, "11_figure2_complexheatmap.png"),
         width_px = 1600, height_px = max(1800, n_rows * 16), res = plot_resolution)
draw(ht, merge_legend = TRUE,
     column_title = "CAZy family counts by stand type and biomass origin (pine/oak/mixed)",
     column_title_gp = gpar(fontsize = 14, fontface = "bold"),
     annotation_legend_list = list(white_rot_legend))

for (r in seq_along(origin_levels)) {
  ys <- substrate_boundaries$boundary_y_npc[substrate_boundaries$origin == origin_levels[r]]
  if (length(ys) == 0) next
  for (c in seq_along(STAND_ORDER_V2)) {
    decorate_heatmap_body(HEATMAP_NAME, row_slice = r, column_slice = c, {
      for (y in ys) {
        grid::grid.lines(x = c(0, 1), y = c(y, y), default.units = "npc",
                          gp = grid::gpar(lty = 3, col = "gray30", lwd = 1))
      }
    })
  }
}

dev.off()

cat("Figure 2 written to", file.path(FIG_DIR, "11_figure2_complexheatmap.png"),
    "(", n_rows, "families x", length(keep_samples), "samples )\n")
