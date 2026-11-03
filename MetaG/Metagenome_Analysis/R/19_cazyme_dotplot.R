# Figure 19: Horizontal dot plot of CAZyme family mean pgc per stand type.
# Rows = family_base sorted by membership tier (Core → Shared → Unique), then pgc.
# Dots colored by STAND_COLORS; left annotation strips for CAZy class, origin,
# substrate, and decay type.
# Outputs to figures/19/with_ash/ and figures/19/without_ash/

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long  <- readRDS(PATH_CAZY_LONG_RDS)
cazy_long2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

WR_DOT_COLOR <- "steelblue3"

# Display labels for substrate (compound), same treatment as STAND_LABELS above:
# COMPOUND_COLORS' lowercase keys are the join/matching values used elsewhere,
# so we recode to capitalized text only for what gets drawn (annotation + legend).
SUBSTRATE_LABELS <- c(
  "cellulose"          = "Cellulose",
  "hemicellulose"      = "Hemicellulose",
  "lignin"             = "Lignin",
  "chitin"             = "Chitin",
  "glucans"            = "Glucans",
  "peptidoglycan"      = "Peptidoglycan",
  "Unclassified/other" = "Unclassified/other"
)
COMPOUND_COLORS_DISPLAY <- setNames(COMPOUND_COLORS, unname(SUBSTRATE_LABELS[names(COMPOUND_COLORS)]))

# One row per family_base from v1 for origin + compound
fam_anno_v1 <- cazy_long %>%
  distinct(family_base, origin, compound) %>%
  group_by(family_base) %>% slice_head(n = 1) %>% ungroup() %>%
  mutate(
    origin   = ifelse(is.na(origin)   | !origin   %in% names(ORIGIN_COLORS),
                      "Unclassified/other", origin),
    compound = ifelse(is.na(compound) | !compound %in% names(COMPOUND_COLORS),
                      "Unclassified/other", compound),
    compound = unname(SUBSTRATE_LABELS[compound])
  )

# One row per family_base from v2 for decay type
fam_decay <- cazy_long2 %>%
  distinct(family_base, decay_type_signal) %>%
  group_by(family_base) %>% slice_head(n = 1) %>% ungroup() %>%
  mutate(decay = case_when(
    decay_type_signal == "white_rot" ~ "White rot",
    decay_type_signal == "both"      ~ "Both",
    TRUE                              ~ "Other"
  ))

ash_subsets <- list(
  list(name = "with_ash",    stands = STAND_ORDER),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "19", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  d <- cazy_long %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  # ---- Mean + SE pgc per family × stand; NA where undetected ----
  pgc_stats <- d %>%
    group_by(family_base, stand_type) %>%
    summarise(mean_pgc  = mean(pgc),
              se_pgc    = sd(pgc) / sqrt(n()),
              total_pgc = sum(pgc), .groups = "drop") %>%
    mutate(mean_pgc = ifelse(total_pgc == 0, NA_real_, mean_pgc),
           se_pgc   = ifelse(total_pgc == 0, NA_real_, se_pgc)) %>%
    select(-total_pgc)

  pgc_means <- pgc_stats %>%
    select(family_base, stand_type, mean_pgc) %>%
    pivot_wider(names_from = stand_type, values_from = mean_pgc,
                values_fill = NA_real_)

  pgc_se_wide <- pgc_stats %>%
    select(family_base, stand_type, se_pgc) %>%
    pivot_wider(names_from = stand_type, values_from = se_pgc,
                values_fill = NA_real_)

  # ---- Membership tier per family ----
  fam_det <- d %>%
    group_by(family_base, stand_type) %>%
    summarise(detected = sum(pgc) > 0, .groups = "drop") %>%
    group_by(family_base) %>%
    summarise(n_det     = sum(detected),
              det_stands = list(as.character(stand_type[detected])),
              .groups   = "drop")

  n_tot <- length(stand_order)
  tier_label <- function(n_det, det_stands) {
    if (n_det == n_tot) return("Core")
    if (n_det >= 2)     return(sprintf("Shared (%d stands)", n_det))
    return(det_stands[1])
  }
  fam_det$tier <- mapply(tier_label, fam_det$n_det, fam_det$det_stands,
                         SIMPLIFY = TRUE, USE.NAMES = FALSE)

  # ---- CAZy class from family_base prefix ----
  fam_class <- data.frame(family_base = pgc_means$family_base) %>%
    mutate(cazy_class = sub("^([A-Z]+).*", "\\1", family_base),
           cazy_class = ifelse(cazy_class %in% names(CLASS_COLORS),
                               cazy_class, "Other"))

  # ---- Tier ordering and final sort ----
  shared_tiers <- if (n_tot >= 3) sprintf("Shared (%d stands)", (n_tot - 1):2) else character(0)
  tier_order         <- c("Core", shared_tiers, stand_order)
  tier_order_display <- c("Core", shared_tiers, unname(STAND_LABELS[stand_order]))

  all_meta <- pgc_means %>%
    left_join(fam_det,    by = "family_base") %>%
    left_join(fam_class,  by = "family_base") %>%
    left_join(fam_anno_v1, by = "family_base") %>%
    left_join(fam_decay,  by = "family_base") %>%
    mutate(
      decay        = ifelse(is.na(decay), "Other", decay),
      overall_mean = rowMeans(across(all_of(stand_order)), na.rm = TRUE),
      tier         = factor(tier, levels = tier_order, labels = tier_order_display)
    ) %>%
    filter(!is.na(tier)) %>%
    slice_max(overall_mean, n = 30) %>%
    arrange(tier, desc(overall_mean))

  n_slices <- length(unique(as.character(all_meta$tier)))

  n_fam <- nrow(all_meta)
  cat(sprintf("%s: %d families\n", sub_info$name, n_fam))

  # pgc matrix (families × stands), NA preserved for undetected stands
  pgc_mat <- as.matrix(all_meta[, stand_order])
  rownames(pgc_mat) <- all_meta$family_base

  se_mat <- as.matrix(
    pgc_se_wide[match(all_meta$family_base, pgc_se_wide$family_base), stand_order]
  )
  lo_mat <- pmax(pgc_mat - se_mat, 0, na.rm = FALSE)
  hi_mat <- pgc_mat + se_mat

  # ---- Annotations ----
  set_col <- STAND_COLORS[stand_order]

  wr_flag <- all_meta$decay %in% c("White rot", "Both")

  left_anno <- rowAnnotation(
    "Class"     = all_meta$cazy_class,
    "Origin"    = all_meta$origin,
    "Substrate" = all_meta$compound,
    "White rot" = local({
      wrf <- wr_flag; dot_col <- WR_DOT_COLOR
      AnnotationFunction(
        fun = function(index, k, n) {
          n_rows <- length(index)
          pushViewport(viewport(xscale = c(0, 1), yscale = c(0.5, n_rows + 0.5)))
          for (i in seq_along(index)) {
            if (wrf[index[i]]) {
              grid.points(0.5, n_rows - i + 1L, pch = 16,
                          size = unit(2, "mm"), default.units = "native",
                          gp = gpar(col = dot_col))
            }
          }
          popViewport()
        },
        which = "row", n = length(wrf), width = unit(0.4, "cm")
      )
    }),
    col = list(
      "Class"     = CLASS_COLORS,
      "Origin"    = ORIGIN_COLORS,
      "Substrate" = COMPOUND_COLORS_DISPLAY
    ),
    annotation_name_gp   = gpar(fontsize = 8, fontface = "bold"),
    annotation_name_side = "top",
    simple_anno_size     = unit(0.4, "cm"),
    show_legend          = TRUE
  )

  x_max    <- max(hi_mat, na.rm = TRUE) * 1.05
  at_vals  <- pretty(c(0, x_max), n = 5)
  at_vals  <- at_vals[at_vals >= 0 & at_vals <= x_max]

  dot_anno <- rowAnnotation(
    annotation_name_rot    = 0,
    annotation_name_side   = "bottom",
    annotation_name_gp     = gpar(fontsize = 9),
    annotation_name_offset = unit(8, "mm"),
    "Mean pseudo-genome counts" = local({
      mm <- pgc_mat; lm <- lo_mat; hm <- hi_mat
      cols <- set_col; xmx <- x_max; at <- at_vals
      AnnotationFunction(
        fun = function(index, k, n) {
          n_rows <- length(index)
          pushViewport(viewport(xscale = c(0, xmx), yscale = c(0.5, n_rows + 0.5),
                                clip = "off"))
          for (i in seq_along(index)) {
            fi    <- index[i]
            y_pos <- n_rows - i + 1L
            for (j in seq_len(ncol(mm))) {
              mn <- mm[fi, j]
              if (!is.na(mn)) {
                lo <- lm[fi, j]; hi <- hm[fi, j]
                if (!is.na(lo) && !is.na(hi)) {
                  grid.segments(lo, y_pos, hi, y_pos,
                                default.units = "native",
                                gp = gpar(col = adjustcolor(cols[j], alpha.f = 0.35), lwd = 1.5))
                }
                grid.points(mn, y_pos, pch = 16,
                            size = unit(2.5, "mm"),
                            default.units = "native",
                            gp = gpar(col = adjustcolor(cols[j], alpha.f = 0.9)))
              }
            }
          }
          # Axis line, tick marks, and labels on bottom slice only
          if (k == n) {
            grid.segments(0, 0.5, xmx, 0.5, default.units = "native",
                          gp = gpar(col = "black"))
            grid.segments(unit(at, "native"), unit(0.5, "native"),
                          unit(at, "native"), unit(0.5, "native") - unit(1.5, "mm"),
                          gp = gpar(col = "black"))
            grid.text(
              label = formatC(at, format = "g"),
              x     = unit(at, "native"),
              y     = unit(0.5, "native") - unit(3, "mm"),
              rot   = 0,
              just  = c("center", "top"),
              gp    = gpar(fontsize = 8)
            )
          }
          popViewport()
        },
        which = "row",
        n     = nrow(pgc_mat),
        width = unit(9, "cm")
      )
    })
  )

  # ---- Stand color legend ----
  lgd_stands <- Legend(
    labels    = unname(STAND_LABELS[stand_order]),
    legend_gp = gpar(fill = set_col),
    title     = "Stand type",
    title_gp  = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 10)
  )

  # ---- Heatmap (zero-width body to manage row_split + labels) ----
  body_mat <- matrix(NA_real_, nrow = n_fam, ncol = 1)
  rownames(body_mat) <- all_meta$family_base

  ht <- Heatmap(
    body_mat,
    col                 = colorRamp2(c(0, 1), c("white", "white")),
    na_col              = "white",
    rect_gp             = gpar(col = NA),
    show_heatmap_legend = FALSE,
    width               = unit(0, "cm"),
    row_split           = all_meta$tier,
    row_title_gp        = gpar(fontsize = 9, fontface = "bold"),
    row_title_side      = "left",
    row_gap             = unit(3, "mm"),
    row_names_gp        = gpar(fontsize = 7),
    show_row_names      = TRUE,
    row_names_side      = "left",
    cluster_rows        = FALSE,
    cluster_row_slices  = FALSE,
    left_annotation     = left_anno,
    right_annotation    = dot_anno,
    border              = FALSE,
    column_title_gp     = gpar(fontsize = 11, fontface = "bold")
  )

  open_png(file.path(out_dir, "19_cazyme_dotplot.png"),
           width_px  = 1200,
           height_px = 300 + 20 * n_fam,
           res       = plot_resolution)

  draw(ht,
       heatmap_legend_list = list(lgd_stands),
       heatmap_legend_side = "right",
       merge_legend        = FALSE,
       padding             = unit(c(6, 6, 6, 6), "mm"))

  # Draw border box around each row-group slice in the dot plot only
  for (sl in seq_len(n_slices)) {
    decorate_annotation("Mean pseudo-genome counts", slice = sl, {
      grid.rect(gp = gpar(fill = NA, col = "gray40", lwd = 1))
    })
  }

  dev.off()
  cat("Saved:", file.path(out_dir, "19_cazyme_dotplot.png"), "\n")
}
