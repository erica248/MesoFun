# Figure 2: ComplexHeatmap of CAZy family counts.
# Rows = individual CAZy families (>=20 total hits + known annotation).
# Columns = individual samples ordered by stand type + optional mean columns.
# MaAsLin3 differential abundance → CLD letters on mean columns.
# Outputs to figures/11/with_ash/ and figures/11/without_ash/

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
  library(maaslin3)
  library(multcompView)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

# Load shared data once
mat_raw    <- read.delim(PATH_CAZY_MATRIX, check.names = FALSE)
stakes_raw <- read.csv(PATH_STAKES) %>% filter(metagenomics == "yes") %>% select(stake, stand_type) %>%
  mutate(stand_type = ifelse(stand_type == "ash or elm", "ash", stand_type))
lookup_raw <- read.csv(PATH_LOOKUP_CSV_V2, check.names = FALSE)
orthodb    <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE) %>% select(sample, orthodb_geo_mean)
stake_abiotic_raw <- read.csv(PATH_STAKE_DATA, check.names = FALSE) %>%
  filter(metagenomics == "yes") %>%
  select(stake, pH, CN_ratio, vwc = `vwc_2026-06-15`)
norm_raw   <- read.delim(PATH_CAZY_MATRIX_NORM, check.names = FALSE)

lookup_primary <- lookup_raw %>%
  transmute(family_base = str_remove(family, "_[0-9]+$"), origin = origin, substrate = compound) %>%
  arrange(family_base, origin, substrate) %>%
  distinct(family_base, .keep_all = TRUE)

white_rot_families <- lookup_raw %>%
  transmute(family_base = str_remove(family, "_[0-9]+$"), decay_type_signal = decay_type_signal) %>%
  filter(decay_type_signal %in% c("white_rot", "both")) %>%
  distinct(family_base) %>%
  pull(family_base)

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash"), width_px = 2600),
  list(name = "without_ash", stands = STAND_ORDER_V2, width_px = 2200)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "11", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  sample_meta <- tibble(sample = setdiff(names(mat_raw), "family")) %>%
    mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
    left_join(stakes_raw, by = "stake") %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order)) %>%
    arrange(stand_type, sample)

  keep_samples <- sample_meta$sample
  cat("Samples included (", sub_info$name, "):", length(keep_samples), "\n")

  sample_meta <- sample_meta %>% left_join(stake_abiotic_raw, by = "stake")

  total_hits   <- rowSums(mat_raw[, keep_samples])
  keep_families <- mat_raw$family[total_hits >= 20]
  cat("Families kept (>=20 hits):", length(keep_families), "of", nrow(mat_raw), "\n")

  mat_filtered <- mat_raw %>% filter(family %in% keep_families)
  mat_vals     <- as.matrix(mat_filtered[, keep_samples])
  rownames(mat_vals) <- mat_filtered$family

  norm_filt <- norm_raw[match(rownames(mat_vals), norm_raw$family), keep_samples]
  mat_log   <- as.matrix(norm_filt)
  rownames(mat_log) <- rownames(mat_vals)

  row_meta <- tibble(family = rownames(mat_log)) %>%
    mutate(family_base = str_remove(family, "_[0-9]+$")) %>%
    left_join(lookup_primary, by = "family_base") %>%
    mutate(white_rot = family_base %in% white_rot_families)

  n_before <- nrow(row_meta)
  row_meta <- row_meta %>% filter(!is.na(origin), origin != "Unknown")
  cat("Families dropped for lacking annotation:", n_before - nrow(row_meta), "of", n_before, "\n")

  origin_levels    <- intersect(c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass"), unique(row_meta$origin))
  substrate_levels <- intersect(names(SUBSTRATE_COLORS_V2), unique(row_meta$substrate))
  row_meta <- row_meta %>%
    mutate(
      origin    = factor(origin,    levels = origin_levels),
      substrate = factor(substrate, levels = substrate_levels)
    ) %>%
    arrange(origin, substrate, family)
  mat_log  <- mat_log[row_meta$family,  , drop = FALSE]
  mat_vals <- mat_vals[row_meta$family, , drop = FALSE]

  # ============================================================
  # MaAsLin3 differential abundance
  # ============================================================

  pgc_mat <- sweep(mat_vals, 2, orthodb$orthodb_geo_mean[match(colnames(mat_vals), orthodb$sample)], FUN = "/")

  maaslin_dir <- file.path("data", "maaslin3_output", sub_info$name)
  dir.create(maaslin_dir, showWarnings = FALSE, recursive = TRUE)

  pgc_df  <- as.data.frame(t(pgc_mat))
  pgc_df$sample <- rownames(pgc_df)
  meta_df <- as.data.frame(sample_meta[, c("sample", "stand_type")])
  rownames(meta_df) <- meta_df$sample

  maaslin_pairwise_q <- function(ref_level, pgc_df, meta_df, out_subdir) {
    meta_run <- meta_df
    meta_run$stand_type <- relevel(factor(meta_run$stand_type), ref = ref_level)
    feat_run <- pgc_df[, setdiff(names(pgc_df), "sample"), drop = FALSE]
    rownames(feat_run) <- pgc_df$sample
    suppressMessages(
      fit <- maaslin3(
        input_data     = feat_run,
        input_metadata = meta_run[, "stand_type", drop = FALSE],
        output         = out_subdir,
        normalization  = "NONE",
        transform      = "LOG",
        fixed_effects  = "stand_type",
        plot_associations = FALSE,
        save_models    = FALSE,
        cores          = 1
      )
    )
    fit$fit_data_abundance$results
  }

  extract_pairwise <- function(res, ref) {
    res %>%
      filter(metadata == "stand_type") %>%
      transmute(
        feature,
        contrast = paste0(ref, "-", value),
        qval     = qval_individual
      )
  }

  cat("Running MaAsLin3 (", length(stand_order), "reference levels)...\n")
  maaslin_results <- lapply(stand_order, function(ref) {
    list(
      ref = ref,
      res = maaslin_pairwise_q(ref, pgc_df, meta_df,
                               file.path(maaslin_dir, paste0("ref_", gsub("[^a-zA-Z0-9]", "_", ref))))
    )
  })

  pairwise_all <- bind_rows(lapply(maaslin_results, function(r) extract_pairwise(r$res, r$ref))) %>%
    mutate(contrast_sorted = sapply(contrast, function(x) {
      parts <- sort(str_split(x, "-", simplify = TRUE)[1, ])
      paste(parts, collapse = "-")
    })) %>%
    group_by(feature, contrast_sorted) %>%
    slice_min(qval, n = 1, with_ties = FALSE) %>%
    ungroup()

  MAASLIN_Q_THRESH <- 0.25

  needed_contrasts <- combn(sort(stand_order), 2, FUN = function(x) paste(x, collapse = "-"))

  cld_letters <- lapply(unique(pairwise_all$feature), function(fam) {
    pw    <- pairwise_all %>% filter(feature == fam)
    pvals <- setNames(pw$qval, pw$contrast_sorted)
    for (nm in needed_contrasts) if (!nm %in% names(pvals)) pvals[[nm]] <- 1.0
    cld <- tryCatch(
      multcompLetters(pvals, threshold = MAASLIN_Q_THRESH)$Letters,
      error = function(e) NULL
    )
    if (is.null(cld)) return(NULL)
    cld
  })
  names(cld_letters) <- unique(pairwise_all$feature)

  sig_families <- pairwise_all %>%
    group_by(feature) %>%
    summarise(min_q = min(qval)) %>%
    filter(min_q < MAASLIN_Q_THRESH) %>%
    pull(feature)
  cat("MaAsLin3: families with at least one significant pairwise contrast (q <", MAASLIN_Q_THRESH, "):",
      length(sig_families), "of", nrow(pgc_mat), "\n")

  # ============================================================
  # Expand matrix: insert mean column at end of each stand-type group
  # ============================================================

  pgc_display <- pgc_mat[row_meta$family, , drop = FALSE]

  mean_cols <- lapply(stand_order, function(st) {
    samps <- sample_meta$sample[sample_meta$stand_type == st]
    rowMeans(pgc_display[, samps, drop = FALSE], na.rm = TRUE)
  })
  names(mean_cols) <- paste0(stand_order, "_mean")
  mean_mat <- do.call(cbind, mean_cols)
  rownames(mean_mat) <- rownames(pgc_display)

  cld_mat_means <- matrix(NA_character_, nrow = nrow(pgc_display), ncol = length(stand_order),
                          dimnames = list(rownames(pgc_display), stand_order))
  for (fam in sig_families) {
    if (!fam %in% rownames(cld_mat_means)) next
    cl <- cld_letters[[fam]]
    if (is.null(cl)) next
    for (st in stand_order) {
      if (st %in% names(cl)) cld_mat_means[fam, st] <- cl[[st]]
    }
  }

  # ============================================================
  # ComplexHeatmap construction
  # ============================================================

  row_anno <- rowAnnotation(
    Origin    = row_meta$origin,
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

  SHOW_MEAN_COLS <- FALSE
  color_max      <- max(pgc_display, na.rm = TRUE)
  HEATMAP_NAME   <- "Pseudo-genome\ncounts"

  sample_col_order <- unlist(lapply(stand_order, function(st)
    sample_meta$sample[sample_meta$stand_type == st]))
  mat_samples  <- pgc_display[, sample_col_order, drop = FALSE]
  sample_stand <- factor(sample_meta$stand_type[match(sample_col_order, sample_meta$sample)],
                         levels = stand_order)

  env_ordered <- sample_meta[match(sample_col_order, sample_meta$sample), ]
  col_labels  <- str_extract(sample_col_order, "\\d{2}-\\d{2}")

  top_anno <- HeatmapAnnotation(
    pH    = env_ordered$pH,
    `C:N` = env_ordered$CN_ratio,
    VWC   = env_ordered$vwc,
    col   = list(
      pH    = colorRamp2(range(env_ordered$pH,       na.rm = TRUE), c("white", "#e6550d")),
      `C:N` = colorRamp2(range(env_ordered$CN_ratio, na.rm = TRUE), c("white", "#31a354")),
      VWC   = colorRamp2(range(env_ordered$vwc,      na.rm = TRUE), c("white", "#3182bd"))
    ),
    annotation_name_gp = gpar(fontsize = 8),
    annotation_height  = unit(rep(5, 3), "mm")
  )

  ht_samples <- Heatmap(
    mat_samples,
    name              = HEATMAP_NAME,
    col               = colorRamp2(c(0, color_max), c("white", "darkblue")),
    row_split         = row_meta$origin,
    column_split      = sample_stand,
    cluster_row_slices    = FALSE,
    cluster_column_slices = FALSE,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    show_column_names = TRUE,
    column_labels     = col_labels,
    column_names_side = "bottom",
    column_names_rot  = 45,
    column_names_gp   = gpar(fontsize = 7),
    row_names_gp      = gpar(fontsize = 6),
    left_annotation   = row_anno,
    top_annotation    = top_anno,
    border            = TRUE,
    column_title_gp   = gpar(fontsize = 14, fontface = "bold"),
    row_title         = sub(" Biomass", "", origin_levels),
    row_title_rot     = 0,
    row_title_gp      = gpar(fontsize = 11, fontface = "bold"),
    width             = unit(8 * length(sample_col_order), "mm")
  )

  if (SHOW_MEAN_COLS) {
    mat_means_ordered <- mean_mat[row_meta$family, paste0(stand_order, "_mean"), drop = FALSE]
    colnames(mat_means_ordered) <- stand_order

    col_anno_means <- HeatmapAnnotation(
      StandType = factor(stand_order, levels = stand_order),
      col = list(StandType = STAND_COLORS[stand_order]),
      annotation_name_gp = gpar(fontsize = 8),
      show_legend = FALSE,
      Label = anno_text(rep("Mean", length(stand_order)),
        gp = gpar(fontsize = 6, fontface = "italic", col = "gray20"),
        rot = 90, just = "left", height = unit(8, "mm")
      )
    )

    cell_fn_means <- function(j, i, x, y, width, height, fill) {
      grid.lines(c(x - width / 2, x - width / 2),
                 c(y - height / 2, y + height / 2),
                 gp = gpar(lty = 2, col = "black", lwd = 1.2))
      st  <- stand_order[j]
      fam <- rownames(mat_means_ordered)[i]
      ltr <- cld_mat_means[fam, st]
      if (!is.na(ltr) && nzchar(ltr)) {
        grid.text(ltr, x, y, gp = gpar(fontsize = 7, fontface = "bold", col = "black"))
      }
    }

    ht_means <- Heatmap(
      mat_means_ordered,
      name             = paste0(HEATMAP_NAME, " (mean)"),
      show_heatmap_legend = FALSE,
      col              = colorRamp2(c(0, max(c(color_max, mean_mat), na.rm = TRUE)),
                                    c("white", "darkblue")),
      row_split        = row_meta$origin,
      cluster_row_slices    = FALSE,
      cluster_column_slices = FALSE,
      cluster_rows     = FALSE,
      cluster_columns  = FALSE,
      show_column_names = FALSE,
      top_annotation   = col_anno_means,
      cell_fun         = cell_fn_means,
      border           = TRUE,
      column_title     = "Group\nmean",
      column_title_gp  = gpar(fontsize = 10),
      row_title_rot    = 0,
      row_title_gp     = gpar(fontsize = 11),
      width            = unit(6 * length(stand_order), "mm")
    )

    ht <- ht_samples + ht_means
  } else {
    ht <- ht_samples
  }

  # Substrate dividers within each origin row-block
  substrate_boundaries <- row_meta %>%
    mutate(row_idx = row_number()) %>%
    group_by(origin) %>%
    group_modify(~ {
      counts <- .x %>% count(substrate, .drop = FALSE) %>% filter(n > 0)
      cum <- cumsum(counts$n)
      tibble(boundary_y_npc = 1 - cum[-length(cum)] / nrow(.x))
    }) %>%
    ungroup()

  n_rows <- nrow(pgc_display)

  open_png(file.path(out_dir, "11_figure2_complexheatmap.png"),
           width_px = sub_info$width_px, height_px = max(1800, n_rows * 16), res = plot_resolution)

  draw(ht, merge_legend = TRUE,
       annotation_legend_list = list(white_rot_legend))

  for (r in seq_along(origin_levels)) {
    ys <- substrate_boundaries$boundary_y_npc[substrate_boundaries$origin == origin_levels[r]]
    if (length(ys) == 0) next
    for (c in seq_len(length(stand_order))) {
      decorate_heatmap_body(HEATMAP_NAME, row_slice = r, column_slice = c, {
        for (y in ys) {
          grid::grid.lines(x = c(0, 1), y = c(y, y), default.units = "npc",
                            gp = grid::gpar(lty = 3, col = "gray30", lwd = 1))
        }
      })
    }
    if (SHOW_MEAN_COLS) {
      ht_name_means <- paste0(HEATMAP_NAME, " (mean)")
      decorate_heatmap_body(ht_name_means, row_slice = r, column_slice = 1, {
        for (y in ys) {
          grid::grid.lines(x = c(0, 1), y = c(y, y), default.units = "npc",
                            gp = grid::gpar(lty = 3, col = "gray30", lwd = 1))
        }
      })
    }
  }

  dev.off()

  cat("Figure 2 written to", file.path(out_dir, "11_figure2_complexheatmap.png"),
      "(", n_rows, "families x",
      length(keep_samples), "samples +", length(stand_order), "means )\n")
}
