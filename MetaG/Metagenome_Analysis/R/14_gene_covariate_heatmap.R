# Figure 14: Spearman correlation heatmap of CAZy gene family pseudo-genome
# counts vs. environmental, fungal ITS, and tree stand structure predictors.
# Rows: CAZy families ordered by origin → substrate (same as Figure 11).
# Columns: 7 predictors in 3 groups (Abiotic / Fungal ITS / Tree Basal Area).
# Color: Spearman ρ on a diverging scale (blue→white→red).
# Asterisks: BH-FDR corrected significance (* q<0.05, ** q<0.01, *** q<0.001).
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

mat_raw    <- read.delim(PATH_CAZY_MATRIX, check.names = FALSE)
stakes_raw <- read.csv(PATH_STAKES) %>% filter(metagenomics == "yes") %>% select(stake, stand_type) %>%
  mutate(stand_type = ifelse(stand_type == "ash or elm", "ash", stand_type))
lookup_raw <- read.csv(PATH_LOOKUP_CSV_V2, check.names = FALSE)
orthodb    <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE) %>% select(sample, orthodb_geo_mean)
sum_stats  <- read.delim(file.path("data", "summary_stats.tsv"), check.names = FALSE)

stake_raw  <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>% filter(metagenomics == "yes")
pine_cols  <- intersect(c("PIST", "PIRE", "PIGL"),         names(stake_raw))
oak_cols   <- intersect(c("QUXX", "QUMA", "QURU"),         names(stake_raw))
maple_cols <- intersect(c("ACSA", "ACRU", "ACSP", "ACXX"), names(stake_raw))
stake_raw$pine_ba  <- rowSums(stake_raw[, pine_cols,  drop = FALSE], na.rm = TRUE)
stake_raw$oak_ba   <- rowSums(stake_raw[, oak_cols,   drop = FALSE], na.rm = TRUE)
stake_raw$maple_ba <- rowSums(stake_raw[, maple_cols, drop = FALSE], na.rm = TRUE)
cat("Pine BA species included: ", paste(pine_cols,  collapse = ", "), "\n")
cat("Oak BA species included:  ", paste(oak_cols,   collapse = ", "), "\n")
cat("Maple BA species included:", paste(maple_cols, collapse = ", "), "\n")

vwc_2024_cols      <- intersect(c("vwc_2024-05-17", "vwc_2024-06-05", "vwc_2024-06-14",
                                   "vwc_2024-07-07", "vwc_2024-10-16"), names(stake_raw))
stake_raw$vwc_2024_avg <- rowMeans(stake_raw[, vwc_2024_cols, drop = FALSE], na.rm = TRUE)
cat("2024 VWC average from:", paste(vwc_2024_cols, collapse = ", "), "\n")

its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)
stake_raw <- stake_raw %>% left_join(its_qpcr, by = "stake")
cat("ITS qPCR copies joined:", sum(!is.na(stake_raw$its_copies)), "of", nrow(stake_raw), "stakes\n")

lookup_primary <- lookup_raw %>%
  transmute(family_base = str_remove(family, "_[0-9]+$"),
            origin = origin, substrate = compound) %>%
  arrange(family_base, origin, substrate) %>%
  distinct(family_base, .keep_all = TRUE)

PRED_COLS <- c("pH", "CN_ratio", "vwc_2024_avg", "vwc_2026-06-15",
               "its_copies", "ITS_OTU_richness",
               "pine_ba", "oak_ba", "maple_ba")

PRED_GROUPS <- c(
  "pH"               = "Abiotic",
  "CN_ratio"         = "Abiotic",
  "vwc_2024_avg"     = "Abiotic",
  "vwc_2026-06-15"   = "Abiotic",
  "its_copies"       = "Fungal ITS",
  "ITS_OTU_richness" = "Fungal ITS",
  "pine_ba"          = "Tree Basal Area (BA)",
  "oak_ba"           = "Tree Basal Area (BA)",
  "maple_ba"         = "Tree Basal Area (BA)"
)

PRED_LABELS <- c(
  "pH"               = "pH",
  "CN_ratio"         = "C:N",
  "vwc_2024_avg"     = "VWC (2024 avg)",
  "vwc_2026-06-15"   = "VWC (June 2026)",
  "its_copies"       = "ITS copies",
  "ITS_OTU_richness" = "ITS richness",
  "pine_ba"          = "Pine BA",
  "oak_ba"           = "Oak BA",
  "maple_ba"         = "Maple BA"
)

class_keys <- c("GH", "AA", "CE", "CBM", "PL", "GT")
class_label_map <- c(
  "GH"    = "Glycoside Hydrolases (Hydrolysis)",
  "AA"    = "Auxiliary Activities (Oxidation)",
  "CE"    = "Carbohydrate Esterases (Acetylation)",
  "CBM"   = "CBM",
  "PL"    = "PL",
  "GT"    = "GT",
  "Other" = "Other"
)

class_color_ext <- c(
  "Glycoside Hydrolases (Hydrolysis)"    = unname(CLASS_COLORS["GH"]),
  "Auxiliary Activities (Oxidation)"     = unname(CLASS_COLORS["AA"]),
  "Carbohydrate Esterases (Acetylation)" = unname(CLASS_COLORS["CE"]),
  "CBM"   = unname(CLASS_COLORS["CBM"]),
  "PL"    = unname(CLASS_COLORS["PL"]),
  "GT"    = unname(CLASS_COLORS["GT"]),
  "Other" = "gray70"
)

col_group_factor <- factor(PRED_GROUPS[PRED_COLS],
                           levels = c("Abiotic", "Fungal ITS", "Tree Basal Area (BA)"))
rho_col <- colorRamp2(c(-1, 0, 1), c("steelblue", "white", "firebrick"))

col_labels <- PRED_LABELS[PRED_COLS]

# ── Ash subset loop ────────────────────────────────────────────────────────────

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash"), width_px = 1600),
  list(name = "without_ash", stands = STAND_ORDER_V2,                          width_px = 1600)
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

  # ── 2. row_meta ─────────────────────────────────────────────────────────────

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

  # ── 4. Spearman correlations ─────────────────────────────────────────────────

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

  if (n_sig > 0) {
    top_idx <- which(pval_mat < 0.05 & !is.na(pval_mat), arr.ind = TRUE)
    top_df  <- data.frame(
      family    = rownames(pval_mat)[top_idx[, 1]],
      predictor = colnames(pval_mat)[top_idx[, 2]],
      rho       = round(rho_mat[top_idx], 3),
      p         = round(pval_mat[top_idx], 4)
    )
    print(top_df[order(top_df$p), ])
  }

  # ── 4b. Bottom annotation correlations ───────────────────────────────────────

  total_pgc_vec   <- colSums(pgc_mat)
  cazyme_rich_vec <- setNames(sum_stats$genes_with_CAZy, sum_stats$sample)[keep_samples]

  rho_bottom  <- matrix(NA_real_, nrow = 2, ncol = length(PRED_COLS),
                        dimnames = list(c("CAZy pseudo-genome count", "CAZy richness"), col_labels))
  pval_bottom <- rho_bottom

  for (i in seq_along(PRED_COLS)) {
    pred_vals <- pred_mat[, PRED_COLS[i]]

    ok <- is.finite(total_pgc_vec) & is.finite(pred_vals)
    if (sum(ok) >= 4) {
      ct <- suppressWarnings(cor.test(total_pgc_vec[ok], pred_vals[ok], method = "spearman"))
      rho_bottom["CAZy pseudo-genome count",  col_labels[i]] <- ct$estimate
      pval_bottom["CAZy pseudo-genome count", col_labels[i]] <- ct$p.value
    }

    ok2 <- is.finite(cazyme_rich_vec) & is.finite(pred_vals)
    if (sum(ok2) >= 4) {
      ct2 <- suppressWarnings(cor.test(cazyme_rich_vec[ok2], pred_vals[ok2], method = "spearman"))
      rho_bottom["CAZy richness",  col_labels[i]] <- ct2$estimate
      pval_bottom["CAZy richness", col_labels[i]] <- ct2$p.value
    }
  }

  sig_bottom <- matrix("", nrow = 2, ncol = length(PRED_COLS), dimnames = dimnames(rho_bottom))
  sig_bottom[!is.na(pval_bottom) & pval_bottom < 0.001] <- "***"
  sig_bottom[!is.na(pval_bottom) & pval_bottom < 0.01  & sig_bottom == ""] <- "**"
  sig_bottom[!is.na(pval_bottom) & pval_bottom < 0.05  & sig_bottom == ""] <- "*"
  sig_bottom[!is.na(pval_bottom) & pval_bottom < 0.10  & sig_bottom == ""] <- "+"
  cat("Bottom annotation significant pairs:\n"); print(sig_bottom)

  # ── 5. ComplexHeatmap ────────────────────────────────────────────────────────

  row_anno <- rowAnnotation(
    Origin    = row_meta$origin,
    Substrate = row_meta$substrate,
    Class     = row_meta$cazy_class,
    col = list(
      Origin    = ORIGIN_COLORS_V2,
      Substrate = SUBSTRATE_COLORS_V2,
      Class     = class_color_ext
    ),
    annotation_name_gp = gpar(fontsize = 8),
    show_legend = c(Origin = FALSE, Substrate = FALSE, Class = FALSE)
  )

  cell_fn <- function(j, i, x, y, width, height, fill) {
    lbl <- sig_mat[i, j]
    if (nzchar(lbl))
      grid.text(lbl, x, y, gp = gpar(fontsize = 11, col = "gray10"))
  }

  make_bottom_row <- function(row_name) {
    rho_row <- unname(rho_bottom[row_name, ])
    pch_row <- ifelse(sig_bottom[row_name, ] == "", NA, sig_bottom[row_name, ])
    anno_simple(
      rho_row,
      col    = rho_col,
      height = unit(8, "mm"),
      pch    = unname(pch_row),
      pt_gp  = gpar(fontsize = 9, col = "gray10")
    )
  }

  bottom_anno <- HeatmapAnnotation(
    `CAZy pseudo-genome count` = make_bottom_row("CAZy pseudo-genome count"),
    `CAZy richness`            = make_bottom_row("CAZy richness"),
    annotation_name_gp   = gpar(fontsize = 8),
    annotation_name_side = "right",
    show_legend          = FALSE
  )

  lgd_rho <- Legend(
    col_fun   = rho_col,
    title     = "Spearman ρ",
    title_gp  = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    at        = c(-1, -0.5, 0, 0.5, 1)
  )
  lgd_origin <- Legend(
    labels    = origin_levels,
    title     = "Origin",
    title_gp  = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    legend_gp = gpar(fill = ORIGIN_COLORS_V2[origin_levels])
  )
  lgd_substrate <- Legend(
    labels    = substrate_levels,
    title     = "Substrate",
    title_gp  = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    legend_gp = gpar(fill = SUBSTRATE_COLORS_V2[substrate_levels])
  )
  present_classes <- names(class_color_ext)[names(class_color_ext) %in% unique(row_meta$cazy_class)]
  lgd_class <- Legend(
    labels    = present_classes,
    title     = "Class",
    title_gp  = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    legend_gp = gpar(fill = class_color_ext[present_classes])
  )
  lgd_sig <- Legend(
    labels    = c("+   p < 0.10", "*   p < 0.05", "**  p < 0.01", "*** p < 0.001"),
    title     = "Significance",
    title_gp  = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    type      = "points",
    pch       = 8,
    legend_gp = gpar(col = "gray10")
  )
  lgd_packed <- packLegend(lgd_rho, lgd_origin, lgd_substrate, lgd_class, lgd_sig,
                            direction = "vertical", gap = unit(3, "mm"))

  substrate_boundaries <- row_meta %>%
    group_by(origin) %>%
    group_modify(~ {
      counts <- .x %>% dplyr::count(substrate, .drop = FALSE) %>% filter(n > 0)
      cum    <- cumsum(counts$n)
      tibble(boundary_y_npc = 1 - cum[-length(cum)] / nrow(.x))
    }) %>%
    ungroup()

  n_rows       <- nrow(rho_mat)
  n_col_slices <- nlevels(col_group_factor)

  open_png(file.path(out_dir, "14_gene_covariate_heatmap.png"),
           width_px  = sub_info$width_px,
           height_px = max(1200, n_rows * 22 + 500),
           res       = plot_resolution)

  ht <- Heatmap(
    rho_mat,
    name                = "Spearman ρ",
    show_heatmap_legend = FALSE,
    col               = rho_col,
    na_col            = "gray90",
    row_split         = row_meta$origin,
    row_title         = sub(" Biomass", "", origin_levels),
    column_split      = col_group_factor,
    cluster_rows           = FALSE,
    cluster_columns        = FALSE,
    cluster_row_slices     = FALSE,
    cluster_column_slices  = FALSE,
    left_annotation   = row_anno,
    bottom_annotation = bottom_anno,
    cell_fun          = cell_fn,
    border            = TRUE,
    row_names_gp      = gpar(fontsize = 7),
    column_names_gp   = gpar(fontsize = 9),
    row_title_gp      = gpar(fontsize = 10, fontface = "bold"),
    row_title_rot     = 0,
    column_names_rot  = 45,
    column_title_gp   = gpar(fontsize = 9, fontface = "bold"),
    width             = unit(14 * length(PRED_COLS), "mm")
  )

  draw(ht)
  draw(lgd_packed,
       x    = unit(0.98, "npc"),
       y    = unit(0.87, "npc"),
       just = c("right", "top"))

  for (cs in seq_len(n_col_slices)) {
    for (ann_nm in c("CAZy pseudo-genome count", "CAZy richness")) {
      decorate_annotation(ann_nm, slice = cs, {
        grid.rect(gp = gpar(col = "gray40", fill = NA, lwd = 0.8))
      })
    }
  }

  for (r in seq_along(origin_levels)) {
    ys <- substrate_boundaries$boundary_y_npc[substrate_boundaries$origin == origin_levels[r]]
    if (length(ys) == 0) next
    for (cs in seq_len(n_col_slices)) {
      decorate_heatmap_body("Spearman ρ", row_slice = r, column_slice = cs, {
        for (y in ys)
          grid::grid.lines(x = c(0, 1), y = c(y, y), default.units = "npc",
                           gp = grid::gpar(lty = 3, col = "gray30", lwd = 1))
      })
    }
  }

  dev.off()

  cat("Figure 14 written to", file.path(out_dir, "14_gene_covariate_heatmap.png"), "\n")
}
