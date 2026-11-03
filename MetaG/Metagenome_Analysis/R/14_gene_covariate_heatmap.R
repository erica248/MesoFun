# Figure 14: Spearman correlation heatmap of CAZy gene family pseudo-genome
# counts vs. environmental, fungal ITS, and mesophication predictors.
# Rows: predictors in 3 groups (Abiotic / Fungal ITS / Mesophication indicators).
# Columns: CAZy families ordered by origin → substrate (same as Figure 11).
# Color: Spearman ρ on a diverging scale (blue→white→red).
# Asterisks: uncorrected significance (+ p<0.10, * p<0.05, ** p<0.01, *** p<0.001).
# Bottom annotation: origin / substrate / class color bars per gene family.
# Right annotation: Spearman ρ of each predictor with total CAZy pgc and richness.
# Outputs to figures/14/with_ash/ and figures/14/without_ash/

suppressMessages({
  library(dplyr)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

# ── Shared data loaded once ────────────────────────────────────────────────────

mat_raw    <- read_cazy_matrix(PATH_CAZY_MATRIX)
stakes_raw <- read.csv(PATH_STAKES) %>% filter(metagenomics == "yes") %>%
  select(stake, stand_type) %>%
  mutate(stand_type = ifelse(stand_type == "ash or elm", "ash", stand_type))
lookup_raw <- read_cazy_lookup()
orthodb    <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE) %>%
  select(sample, orthodb_geo_mean)
sum_stats  <- read.delim(file.path("data", "summary_stats.tsv"), check.names = FALSE)

stake_raw <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
  filter(metagenomics == "yes")

# 2024 VWC average
vwc_2024_cols      <- intersect(c("vwc_2024-05-17", "vwc_2024-06-05", "vwc_2024-06-14",
                                   "vwc_2024-07-07", "vwc_2024-10-16"), names(stake_raw))
stake_raw$vwc_2024_avg <- rowMeans(stake_raw[, vwc_2024_cols, drop = FALSE], na.rm = TRUE)
cat("2024 VWC average from:", paste(vwc_2024_cols, collapse = ", "), "\n")

# ITS qPCR copies
its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)
stake_raw <- stake_raw %>% left_join(its_qpcr, by = "stake")
cat("ITS qPCR copies joined:", sum(!is.na(stake_raw$its_copies)), "of", nrow(stake_raw), "stakes\n")

# Saprotroph relative abundance from ITS clean
its_clean <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
sap_pct_df <- its_clean %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = TRUE),
    sap_reads   = sum(read_count[grepl("saprotroph", primary_lifestyle, ignore.case = TRUE)],
                      na.rm = TRUE),
    sap_pct     = sap_reads / total_reads,
    .groups = "drop"
  ) %>%
  select(stake, sap_pct)
stake_raw <- stake_raw %>% left_join(sap_pct_df, by = "stake")
cat("Saprotroph pct joined:", sum(!is.na(stake_raw$sap_pct)), "of", nrow(stake_raw), "stakes\n")

# AM basal area and stem count
stake_raw$am_ba   <- stake_raw$basal_area_cm2_per_m2_AM
stake_raw$stems_am <- stake_raw$stems_per_m2_AM

lookup_primary <- lookup_raw %>%
  transmute(family_base = str_remove(family, "_[0-9]+$"),
            origin = origin, substrate = compound) %>%
  arrange(family_base, origin, substrate) %>%
  distinct(family_base, .keep_all = TRUE)

PRED_COLS <- c("pH", "CN_ratio", "vwc_2024_avg",
               "its_copies", "ITS_OTU_richness", "sap_pct",
               "am_ba", "stems_am")

PRED_GROUPS <- c(
  "pH"               = "Abiotic",
  "CN_ratio"         = "Abiotic",
  "vwc_2024_avg"     = "Abiotic",
  "its_copies"       = "Fungal ITS",
  "ITS_OTU_richness" = "Fungal ITS",
  "sap_pct"          = "Fungal ITS",
  "am_ba"            = "Mesophication\nindicators",
  "stems_am"         = "Mesophication\nindicators"
)

PRED_LABELS <- c(
  "pH"               = "pH",
  "CN_ratio"         = "C:N",
  "vwc_2024_avg"     = "VWC",
  "its_copies"       = "ITS copies",
  "ITS_OTU_richness" = "ITS richness",
  "sap_pct"          = "Saprotroph %",
  "am_ba"            = "AM basal area",
  "stems_am"         = "AM stem count"
)

class_keys <- c("GH", "AA", "CE", "CBM", "PL", "GT")
class_label_map <- c(
  "GH"    = "Glycoside Hydrolases (Hydrolysis)",
  "AA"    = "Auxiliary Activities (Oxidation)",
  "CE"    = "Carbohydrate Esterases (Acetylation)",
  "CBM"   = "CBM (Carbohydrate-binding)",
  "PL"    = "PL",
  "GT"    = "GT",
  "Other" = "Other"
)

class_color_ext <- c(
  "Glycoside Hydrolases (Hydrolysis)"    = unname(CLASS_COLORS["GH"]),
  "Auxiliary Activities (Oxidation)"     = unname(CLASS_COLORS["AA"]),
  "Carbohydrate Esterases (Acetylation)" = unname(CLASS_COLORS["CE"]),
  "CBM (Carbohydrate-binding)"   = unname(CLASS_COLORS["CBM"]),
  "PL"    = unname(CLASS_COLORS["PL"]),
  "GT"    = unname(CLASS_COLORS["GT"]),
  "Other" = "gray70"
)

row_group_factor <- factor(PRED_GROUPS[PRED_COLS],
                           levels = unique(PRED_GROUPS[PRED_COLS]))
rho_col   <- colorRamp2(c(-1, 0, 1), c("steelblue", "white", "firebrick"))
col_labels <- PRED_LABELS[PRED_COLS]

# Significance legend as a hand-built two-column grob (symbol | p-value text).
# ComplexHeatmap's Legend(type="points") lays out one column per swatch, so the
# description text would only align to the widest *symbol* column (fine for
# swatches, but the +/*/**/*** column widths differ, leaving "p < ..." ragged).
# Building the grob directly gives each column a single shared x, and the
# `cl = "legend_body"` class + explicit width/height attributes let it plug into
# Legend()/packLegend() exactly like a built-in legend (ComplexHeatmap dispatches
# grobWidth/grobHeight for that class from those attributes).
build_sig_legend_grob <- function() {
  title_gp <- gpar(fontsize = 10, fontface = "bold", col = "black")
  row_gp   <- gpar(fontsize = 9, col = "gray10")
  symbols  <- c("+", "*", "**", "***")
  descs    <- c("p < 0.10", "p < 0.05", "p < 0.01", "p < 0.001")

  title_h <- convertHeight(grobHeight(textGrob("Significance", gp = title_gp)), "mm", valueOnly = TRUE)
  row_h   <- convertHeight(grobHeight(textGrob(descs[1], gp = row_gp)), "mm", valueOnly = TRUE)
  row_pad   <- 1.4
  title_pad <- 1.8

  sym_w  <- convertWidth(max(do.call(unit.c, lapply(symbols, function(s) grobWidth(textGrob(s, gp = row_gp))))), "mm", valueOnly = TRUE)
  desc_w <- convertWidth(max(do.call(unit.c, lapply(descs,   function(s) grobWidth(textGrob(s, gp = row_gp))))), "mm", valueOnly = TRUE)
  title_w <- convertWidth(grobWidth(textGrob("Significance", gp = title_gp)), "mm", valueOnly = TRUE)
  col_gap <- 2

  n       <- length(symbols)
  y_rows  <- title_h + title_pad + (seq_len(n) - 1) * (row_h + row_pad)
  total_h <- y_rows[n] + row_h
  total_w <- max(title_w, sym_w + col_gap + desc_w)

  gl <- list(
    textGrob("Significance", x = unit(0, "mm"), y = unit(total_h, "mm"),
             just = c("left", "top"), gp = title_gp),
    textGrob(symbols, x = unit(0, "mm"), y = unit(total_h - y_rows, "mm"),
             just = c("left", "top"), gp = row_gp),
    textGrob(descs, x = unit(sym_w + col_gap, "mm"), y = unit(total_h - y_rows, "mm"),
             just = c("left", "top"), gp = row_gp)
  )
  class(gl) <- "gList"
  gt <- gTree(children = gl, cl = "legend_body")
  attr(gt, "width")  <- unit(total_w, "mm")
  attr(gt, "height") <- unit(total_h, "mm")
  gt
}

# ── Ash subset loop ────────────────────────────────────────────────────────────

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "14", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ── 1. pgc_mat ──────────────────────────────────────────────────────────────

  sample_meta <- tibble(sample = setdiff(names(mat_raw), "family")) %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(stakes_raw, by = "stake") %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order)) %>%
    arrange(stand_type, sample)
  keep_samples <- sample_meta$sample
  cat("Samples (", sub_info$name, "):", length(keep_samples), "\n")

  total_hits    <- rowSums(mat_raw[, keep_samples])
  keep_families <- mat_raw$family[total_hits >= 20]
  mat_filt      <- mat_raw[mat_raw$family %in% keep_families, ]
  mat_vals      <- as.matrix(mat_filt[, keep_samples])
  rownames(mat_vals) <- mat_filt$family

  pgc_mat <- sweep(mat_vals, 2,
                   orthodb$orthodb_geo_mean[match(keep_samples, orthodb$sample)],
                   FUN = "/")

  # ── 2. row_meta (gene family metadata, will become column metadata) ──────────

  row_meta <- tibble(family = rownames(pgc_mat)) %>%
    mutate(family_base = str_remove(family, "_[0-9]+$")) %>%
    left_join(lookup_primary, by = "family_base")

  row_meta <- row_meta %>% filter(!is.na(origin), origin != "Unknown")
  cat("Families after annotation filter:", nrow(row_meta), "of", nrow(pgc_mat), "\n")

  origin_levels <- intersect(c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass"),
                              unique(row_meta$origin))

  row_meta <- row_meta %>%
    mutate(substrate = if_else(substrate %in% names(SUBSTRATE_COLORS_V2),
                               substrate, "Other"))

  substrate_levels <- intersect(names(SUBSTRATE_COLORS_V2), unique(row_meta$substrate))

  row_meta <- row_meta %>%
    mutate(origin    = factor(origin,    levels = origin_levels),
           substrate = factor(substrate, levels = substrate_levels)) %>%
    arrange(origin, substrate, family)

  row_meta$cazy_class <- sub(paste0("^(", paste(class_keys, collapse = "|"), ").*"),
                             "\\1", row_meta$family)
  row_meta$cazy_class[!row_meta$cazy_class %in% class_keys] <- "Other"
  row_meta$cazy_class <- class_label_map[row_meta$cazy_class]

  pgc_mat <- pgc_mat[row_meta$family, , drop = FALSE]

  # ── 3. Predictor matrix ──────────────────────────────────────────────────────

  sample_meta_ext <- sample_meta %>%
    left_join(stake_raw[, c("stake", PRED_COLS)], by = "stake")

  pred_mat <- as.matrix(sample_meta_ext[, PRED_COLS])
  rownames(pred_mat) <- sample_meta_ext$sample

  cat("\nMissing values per predictor:\n")
  print(colSums(is.na(pred_mat)))

  # ── 4. Spearman correlations (families × predictors, then transposed) ────────
  # rho_mat: n_families × n_preds — will be transposed for the heatmap

  rho_mat  <- matrix(NA_real_, nrow = nrow(pgc_mat), ncol = length(PRED_COLS),
                     dimnames = list(row_meta$family, col_labels))
  pval_mat <- rho_mat

  for (fam in rownames(rho_mat)) {
    pgc_vals <- pgc_mat[fam, ]
    for (i in seq_along(PRED_COLS)) {
      pred_vals <- pred_mat[, PRED_COLS[i]]
      ok <- is.finite(pgc_vals) & is.finite(pred_vals)
      if (sum(ok) < 4) next
      ct <- suppressWarnings(cor.test(pgc_vals[ok], pred_vals[ok], method = "spearman"))
      rho_mat[fam,  col_labels[i]] <- ct$estimate
      pval_mat[fam, col_labels[i]] <- ct$p.value
    }
  }

  sig_mat <- matrix("", nrow = nrow(pval_mat), ncol = ncol(pval_mat),
                    dimnames = dimnames(pval_mat))
  sig_mat[!is.na(pval_mat) & pval_mat < 0.001] <- "***"
  sig_mat[!is.na(pval_mat) & pval_mat < 0.01  & sig_mat == ""] <- "**"
  sig_mat[!is.na(pval_mat) & pval_mat < 0.05  & sig_mat == ""] <- "*"
  sig_mat[!is.na(pval_mat) & pval_mat < 0.10  & sig_mat == ""] <- "+"

  n_sig <- sum(sig_mat != "")
  cat("\nSignificant gene x predictor pairs (p < 0.05, uncorrected):", n_sig,
      "of", sum(!is.na(pval_mat)), "tested\n")

  # Transpose for heatmap: rows = predictors, cols = families
  rho_mat_t  <- t(rho_mat)
  sig_mat_t  <- t(sig_mat)

  # ── 4b. Right annotation: predictor correlations with total CAZy pgc / richness ─

  total_pgc_df    <- read_total_cazy_pgc()
  total_pgc_vec   <- setNames(total_pgc_df$pgc, total_pgc_df$sample)[keep_samples]
  cazyme_rich_vec <- setNames(sum_stats$genes_with_CAZy, sum_stats$sample)[keep_samples]

  rho_right  <- matrix(NA_real_, nrow = length(PRED_COLS), ncol = 2,
                       dimnames = list(col_labels, c("CAZyme pseudo-genome counts", "CAZyme richness")))
  pval_right <- rho_right

  for (i in seq_along(PRED_COLS)) {
    pred_vals <- pred_mat[, PRED_COLS[i]]

    ok <- is.finite(total_pgc_vec) & is.finite(pred_vals)
    if (sum(ok) >= 4) {
      ct <- suppressWarnings(cor.test(total_pgc_vec[ok], pred_vals[ok], method = "spearman"))
      rho_right[col_labels[i], "CAZyme pseudo-genome counts"]   <- ct$estimate
      pval_right[col_labels[i], "CAZyme pseudo-genome counts"]  <- ct$p.value
    }

    ok2 <- is.finite(cazyme_rich_vec) & is.finite(pred_vals)
    if (sum(ok2) >= 4) {
      ct2 <- suppressWarnings(cor.test(cazyme_rich_vec[ok2], pred_vals[ok2], method = "spearman"))
      rho_right[col_labels[i], "CAZyme richness"]  <- ct2$estimate
      pval_right[col_labels[i], "CAZyme richness"] <- ct2$p.value
    }
  }

  sig_right <- matrix("", nrow = length(PRED_COLS), ncol = 2, dimnames = dimnames(rho_right))
  sig_right[!is.na(pval_right) & pval_right < 0.001] <- "***"
  sig_right[!is.na(pval_right) & pval_right < 0.01  & sig_right == ""] <- "**"
  sig_right[!is.na(pval_right) & pval_right < 0.05  & sig_right == ""] <- "*"
  sig_right[!is.na(pval_right) & pval_right < 0.10  & sig_right == ""] <- "+"
  cat("Right annotation significant pairs:\n"); print(sig_right)

  # ── 5. ComplexHeatmap ────────────────────────────────────────────────────────

  # Top annotation: origin / substrate / class per gene family (column)
  # Listed Origin first → topmost; Class last → closest to heatmap body
  top_anno <- HeatmapAnnotation(
    Origin    = row_meta$origin,
    Substrate = row_meta$substrate,
    Class     = row_meta$cazy_class,
    col = list(
      Origin    = ORIGIN_COLORS_V2,
      Substrate = SUBSTRATE_COLORS_V2,
      Class     = class_color_ext
    ),
    annotation_name_gp   = gpar(fontsize = 10),
    annotation_name_side = "left",
    show_legend = c(Origin = FALSE, Substrate = FALSE, Class = FALSE)
  )

  # Cell function: asterisks from transposed sig_mat
  cell_fn <- function(j, i, x, y, width, height, fill) {
    lbl <- sig_mat_t[i, j]
    if (nzchar(lbl)) {
      vj <- if (grepl("\\*", lbl)) 0.8 else 0.5
      grid.text(lbl, x, y, rot = 90, hjust = 0.5, vjust = vj,
                gp = gpar(fontsize = 10, col = "gray10"))
    }
  }

  # Right annotation: predictor × (total pgc, richness) correlations
  make_right_col <- function(metric_name) {
    rho_vals <- unname(rho_right[, metric_name])
    pch_vals <- ifelse(sig_right[, metric_name] == "", NA, sig_right[, metric_name])
    anno_simple(
      rho_vals,
      col   = rho_col,
      width = unit(8, "mm"),
      pch   = pch_vals,
      pt_gp = gpar(fontsize = 10, col = "gray10")
    )
  }

  right_anno <- rowAnnotation(
    pgc      = make_right_col("CAZyme pseudo-genome counts"),
    richness = make_right_col("CAZyme richness"),
    show_annotation_name = FALSE,
    show_legend          = FALSE
  )

  # Legends
  lgd_rho <- Legend(
    col_fun   = rho_col,
    title     = "Spearman ρ",
    title_gp  = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9),
    at        = c(-1, -0.5, 0, 0.5, 1)
  )
  lgd_origin <- Legend(
    labels    = origin_levels,
    title     = "Origin",
    title_gp  = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9),
    legend_gp = gpar(fill = ORIGIN_COLORS_V2[origin_levels])
  )
  lgd_substrate <- Legend(
    labels    = substrate_levels,
    title     = "Substrate",
    title_gp  = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9),
    legend_gp = gpar(fill = SUBSTRATE_COLORS_V2[substrate_levels])
  )
  present_classes <- names(class_color_ext)[names(class_color_ext) %in% unique(row_meta$cazy_class)]
  lgd_class <- Legend(
    labels    = present_classes,
    title     = "Class",
    title_gp  = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9),
    legend_gp = gpar(fill = class_color_ext[present_classes])
  )
  lgd_sig <- Legend(grob = build_sig_legend_grob(), title = "")
  # Vertical substrate boundary lines (within each origin column slice)
  substrate_boundaries <- row_meta %>%
    group_by(origin) %>%
    group_modify(~ {
      counts <- .x %>% dplyr::count(substrate, .drop = FALSE) %>% filter(n > 0)
      cum    <- cumsum(counts$n)
      tibble(boundary_x_npc = cum[-length(cum)] / nrow(.x))
    }) %>%
    ungroup()

  n_families   <- nrow(rho_mat)
  n_preds      <- length(PRED_COLS)
  n_row_slices <- nlevels(row_group_factor)
  n_col_slices <- length(origin_levels)

  # open_png(width_px) converts as: inches = width_px / 150, then png() at 600dpi → ×4 pixels.
  # So pass mm / 25.4 * 150 = mm * 5.906 to get the desired physical size on disk.
  # Width: 3mm per family + 100mm for row labels/titles/right-annotation/padding.
  # Height: 8mm per predictor + 140mm for col labels/top-anno/col-titles/row-gaps/bottom-legend.
  mm2lpx    <- 150 / 25.4
  width_px  <- ceiling((n_families * 3 + 100) * mm2lpx)
  height_px <- ceiling((n_preds   * 8 + 126) * mm2lpx)

  open_png(file.path(out_dir, "14_gene_covariate_heatmap.png"),
           width_px  = width_px,
           height_px = height_px,
           res       = plot_resolution)

  ht <- Heatmap(
    rho_mat_t,
    name                = "Spearman ρ",
    show_heatmap_legend = FALSE,
    col                 = rho_col,
    na_col              = "gray90",
    row_split           = row_group_factor,
    row_title_gp        = gpar(fontsize = 11, fontface = "bold"),
    row_title_rot       = 0,
    column_split        = factor(row_meta$origin, levels = origin_levels),
    column_title        = sub(" Biomass", "", origin_levels),
    column_title_gp     = gpar(fontsize = 12, fontface = "bold"),
    cluster_rows           = FALSE,
    cluster_columns        = FALSE,
    cluster_row_slices     = FALSE,
    cluster_column_slices  = FALSE,
    right_annotation    = right_anno,
    top_annotation      = top_anno,
    cell_fun            = cell_fn,
    border              = TRUE,
    row_names_gp        = gpar(fontsize = 11),
    column_names_gp     = gpar(fontsize = 7),
    column_names_rot    = 90,
    width               = unit(n_families * 3, "mm"),
    height              = unit(8 * n_preds, "mm")
  )

  # 46mm bottom pad reserves space for the horizontal legend below the heatmap
  draw(ht, padding = unit(c(46, 5, 7, 5), "mm"))

  for (rs in seq_len(n_row_slices)) {
    for (ann_nm in c("pgc", "richness")) {
      decorate_annotation(ann_nm, slice = rs, {
        grid.rect(gp = gpar(col = "gray40", fill = NA, lwd = 0.8))
      })
    }
  }

  # Column labels drawn once at the top of the annotation strip (slice 1 = topmost / Abiotic).
  # pushViewport(clip=FALSE) lets text extend above the annotation body boundary.
  # Each annotation column is 8mm wide; "Total" is centred between the two columns at
  # x = right-edge-of-pgc + 4mm (≈ midpoint of the combined 16mm strip).
  # "Total" header: horizontal, above both annotation columns — drawn in topmost slice
  decorate_annotation("pgc", slice = 1, {
    pushViewport(viewport(clip = FALSE))
    grid.text("Total",
              x = unit(1, "npc"),
              y = unit(1, "npc") + unit(2, "mm"),
              rot = 0, just = c("centre", "bottom"),
              gp = gpar(fontsize = 13, fontface = "bold"))
    popViewport()
  })
  # Per-column vertical labels: below the annotation strip — drawn in bottommost slice.
  # just = c("right", "centre"): "right" (hjust=1) places the top end of the rotated
  # text at the anchor, so the label hangs downward from the bottom edge of the strip.
  decorate_annotation("pgc", slice = n_row_slices, {
    pushViewport(viewport(clip = FALSE))
    grid.text("pseudo-genome counts",
              x = unit(0.5, "npc"), y = unit(0, "npc") - unit(2, "mm"),
              rot = 90, just = c("right", "centre"),
              gp = gpar(fontsize = 11))
    popViewport()
  })
  decorate_annotation("richness", slice = n_row_slices, {
    pushViewport(viewport(clip = FALSE))
    grid.text("richness",
              x = unit(0.5, "npc"), y = unit(0, "npc") - unit(2, "mm"),
              rot = 90, just = c("right", "centre"),
              gp = gpar(fontsize = 11))
    popViewport()
  })

  for (r in seq_along(origin_levels)) {
    xs <- substrate_boundaries$boundary_x_npc[substrate_boundaries$origin == origin_levels[r]]
    if (length(xs) == 0) next
    for (rs in seq_len(n_row_slices)) {
      decorate_heatmap_body("Spearman ρ", row_slice = rs, column_slice = r, {
        for (x in xs)
          grid::grid.lines(x = c(x, x), y = c(0, 1), default.units = "npc",
                           gp = grid::gpar(lty = 3, col = "gray30", lwd = 1))
      })
    }
  }

  # Horizontal legend centered in the 55mm bottom padding strip
  lgd_horiz <- packLegend(lgd_rho, lgd_origin, lgd_substrate, lgd_class, lgd_sig,
                           direction = "horizontal", gap = unit(6, "mm"))
  draw(lgd_horiz,
       x    = unit(0.5, "npc"),
       y    = unit(43, "mm"),
       just = c("center", "top"))

  dev.off()

  cat("Figure 14 written to", file.path(out_dir, "14_gene_covariate_heatmap.png"), "\n")
}
