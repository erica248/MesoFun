# Figure 18: UpSet plot of CAZyme families (family_base) per stand type.
# Membership: any detection (total pgc > 0) within a stand type — presence/absence.
# Top annotation shows origin + substrate composition of each intersection.
# Outputs to figures/18/with_ash/ and figures/18/without_ash/

suppressMessages({
  library(dplyr)
  library(ComplexHeatmap)
  library(grid)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long <- readRDS(PATH_CAZY_LONG_RDS)

ori_levels  <- c("Plant biomass", "Fungal biomass", "Bacterial biomass", "Unclassified/other")
ori_colors  <- ORIGIN_COLORS[ori_levels]

comp_levels <- c("cellulose", "hemicellulose", "lignin", "chitin", "glucans",
                 "peptidoglycan", "Unclassified/other")
comp_colors <- COMPOUND_COLORS[comp_levels]

ash_subsets <- list(
  list(name = "with_ash",    stands = STAND_ORDER),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "18", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  d <- cazy_long %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  # ---- Membership: all family_base with any detection in each stand ----
  mem_list <- setNames(lapply(stand_order, function(st) {
    fams <- d %>%
      filter(stand_type == st) %>%
      group_by(family_base) %>%
      summarise(total_pgc = sum(pgc), .groups = "drop") %>%
      filter(total_pgc > 0) %>%
      pull(family_base)
    cat(sprintf("  %-6s  n = %d families detected\n", st, length(fams)))
    fams
  }), stand_order)

  comb_mat <- make_comb_mat(mem_list)
  comb_mat <- comb_mat[comb_size(comb_mat) > 0]

  # ---- Origin lookup: one origin per family_base ----
  fam_origin <- d %>%
    distinct(family_base, origin) %>%
    mutate(origin = ifelse(is.na(origin) | !origin %in% ori_levels,
                           "Unclassified/other", origin)) %>%
    group_by(family_base) %>% slice_head(n = 1) %>% ungroup()

  # ---- Compound/substrate lookup: one compound per family_base ----
  fam_comp <- d %>%
    distinct(family_base, compound) %>%
    mutate(compound = ifelse(is.na(compound) | !compound %in% comp_levels,
                             "Unclassified/other", compound)) %>%
    group_by(family_base) %>% slice_head(n = 1) %>% ungroup()

  # Helper: build count matrix (levels × n_combinations) for a given lookup
  comb_count_mat <- function(comb_mat, fam_lut, col_name, levels) {
    mat <- vapply(comb_name(comb_mat), function(cn) {
      fams <- extract_comb(comb_mat, cn)
      vals <- fam_lut[[col_name]][match(fams, fam_lut$family_base)]
      vals[is.na(vals)] <- levels[length(levels)]   # last level = "Unclassified/other"
      as.integer(table(factor(vals, levels = levels)))
    }, integer(length(levels)))
    rownames(mat) <- levels
    mat
  }

  ori_mat  <- comb_count_mat(comb_mat, fam_origin, "origin",   ori_levels)
  comp_mat <- comb_count_mat(comb_mat, fam_comp,   "compound", comp_levels)

  # Drop rows that never appear
  ori_mat_use  <- ori_mat[ rowSums(ori_mat)  > 0, , drop = FALSE]
  comp_mat_use <- comp_mat[rowSums(comp_mat) > 0, , drop = FALSE]
  ori_col_use  <- ori_colors[ rownames(ori_mat_use)]
  comp_col_use <- comp_colors[rownames(comp_mat_use)]

  set_col <- STAND_COLORS[set_name(comb_mat)]   # named lookup, order-safe

  # ---- Top annotation: origin + substrate stacked bars ----
  top_anno <- HeatmapAnnotation(
    "Origin" = anno_barplot(
      t(ori_mat_use),
      gp         = gpar(fill = ori_col_use, col = NA),
      beside     = FALSE,
      axis_param = list(side = "left", gp = gpar(fontsize = 7))
    ),
    "Substrate" = anno_barplot(
      t(comp_mat_use),
      gp         = gpar(fill = comp_col_use, col = NA),
      beside     = FALSE,
      axis_param = list(side = "left", gp = gpar(fontsize = 7))
    ),
    annotation_height    = unit(c(3, 3), "cm"),
    annotation_name_side = "left",
    annotation_name_gp   = gpar(fontsize = 8)
  )

  # ---- Right annotation: set sizes colored by stand ----
  right_anno <- rowAnnotation(
    "Set size" = anno_barplot(
      set_size(comb_mat),
      gp         = gpar(fill = set_col, col = NA),
      axis_param = list(side = "bottom", gp = gpar(fontsize = 7))
    ),
    width                = unit(3, "cm"),
    annotation_name_side = "bottom",
    annotation_name_gp   = gpar(fontsize = 8)
  )

  # ---- Legends ----
  lgd_ori <- Legend(
    labels    = names(ori_col_use),
    legend_gp = gpar(fill = ori_col_use),
    title     = "Origin",
    title_gp  = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
  lgd_comp <- Legend(
    labels    = names(comp_col_use),
    legend_gp = gpar(fill = comp_col_use),
    title     = "Substrate",
    title_gp  = gpar(fontsize = 9, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )

  ht <- UpSet(
    comb_mat,
    set_order        = stand_order,
    comb_order       = order(comb_size(comb_mat), decreasing = TRUE),
    top_annotation   = top_anno,
    right_annotation = right_anno,
    pt_size          = unit(4, "mm"),
    lwd              = 2,
    row_names_gp     = gpar(col = set_col, fontsize = 11, fontface = "bold"),
    column_title     = sprintf("CAZyme family detection per stand type (%s)", sub_info$name),
    column_title_gp  = gpar(fontsize = 11, fontface = "bold")
  )

  open_png(file.path(out_dir, "18_upset_top_families.png"),
           width_px  = 1800,
           height_px = 1100 + 120 * length(stand_order),
           res       = plot_resolution)

  draw(ht,
       heatmap_legend_list = list(lgd_ori, lgd_comp),
       heatmap_legend_side = "right",
       padding             = unit(c(6, 6, 6, 6), "mm"))

  dev.off()
  cat("Saved:", file.path(out_dir, "18_upset_top_families.png"), "\n")
}
