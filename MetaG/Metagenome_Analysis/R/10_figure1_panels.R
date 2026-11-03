# Figure 1: paneled crossbar plot of CAZyme pseudo-genome counts by origin x substrate.
# Layout: "All [Origin]" column leftmost, dotted-line gap, then individual substrates.
# Y-axis label only on leftmost (All) panel per row.
# Outputs to figures/10/with_ash/ and figures/10/without_ash/

suppressMessages({
  library(dplyr)
  library(tidyr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_stats.R")

all_cazy_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS)

ORIGINS <- c("Plant Biomass", "Fungal Biomass", "Bacterial Biomass")
MAIN_SUBSTRATES <- list(
  "Plant Biomass"     = c("Cellulose", "Hemicellulose", "Lignin"),
  "Fungal Biomass"    = c("Chitin", "Glucans"),
  "Bacterial Biomass" = c("Peptidoglycan")
)

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "10", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- all_cazy_v2 %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  origin_data <- cazy_long_v2 %>% filter(origin %in% ORIGINS)

  origin_data <- origin_data %>%
    rowwise() %>%
    mutate(substrate_panel = if (substrate %in% MAIN_SUBSTRATES[[origin]]) substrate else "Other") %>%
    ungroup()

  panel_cols_per_origin <- lapply(ORIGINS, function(o) {
    cols <- MAIN_SUBSTRATES[[o]]
    has_other <- any(origin_data$origin == o & origin_data$substrate_panel == "Other")
    if (has_other) cols <- c(cols, "Other")
    cols
  })
  names(panel_cols_per_origin) <- ORIGINS

  max_subcols <- max(lengths(panel_cols_per_origin))
  ncol_total  <- 1L + 1L + max_subcols  # All | gap | substrates...

  # Build layout: col 1 = All, col 2 = gap, cols 3+ = substrates.
  # Drawing order per row: All first, then substrates, then gap last
  # (layout() maps figure number -> cell regardless of spatial order).
  panel_specs <- list()
  layout_mat  <- matrix(0L, nrow = length(ORIGINS), ncol = ncol_total)
  panel_idx   <- 1L

  for (r in seq_along(ORIGINS)) {
    o    <- ORIGINS[r]
    cols <- panel_cols_per_origin[[o]]

    layout_mat[r, 1]         <- panel_idx
    panel_specs[[panel_idx]] <- list(kind = "all", origin = o, label = paste("All", o))
    panel_idx <- panel_idx + 1L

    for (c in seq_along(cols)) {
      layout_mat[r, c + 2L]   <- panel_idx
      panel_specs[[panel_idx]] <- list(kind = "sub", origin = o, label = cols[c])
      panel_idx <- panel_idx + 1L
    }

    layout_mat[r, 2L]        <- panel_idx
    panel_specs[[panel_idx]] <- list(kind = "gap")
    panel_idx <- panel_idx + 1L
  }

  col_widths <- c(1.2, 0.3, rep(1, max_subcols))

  csv_rows <- list()

  open_png(file.path(out_dir, "10_figure1_panels.png"),
           width_px = 230 * ncol_total, height_px = 280 * length(ORIGINS) + 200,
           res = plot_resolution)
  minimal_par(mar = c(5, 4, 2.5, 1))
  layout(layout_mat, widths = col_widths)

  for (spec in panel_specs) {
    if (spec$kind == "gap") {
      old_par <- par(mar = c(0, 0, 0, 0))
      plot.new()
      lines(c(0.5, 0.5), c(0, 1), lty = 3, col = "grey55", lwd = 1.0)
      par(old_par)
    } else {
      if (spec$kind == "all") {
        d <- origin_data %>%
          filter(origin == spec$origin) %>%
          distinct(sample, family, stand_type, count, orthodb_geo_mean) %>%
          group_by(sample, stand_type) %>%
          summarise(raw_sum  = sum(count),
                    geo_mean = first(orthodb_geo_mean), .groups = "drop")
      } else {
        d <- origin_data %>%
          filter(origin == spec$origin, substrate_panel == spec$label) %>%
          group_by(sample, stand_type) %>%
          summarise(raw_sum  = sum(count),
                    geo_mean = first(orthodb_geo_mean), .groups = "drop")
      }
      d <- d %>% mutate(pgc = raw_sum / geo_mean)

      stat <- auto_cld(d$pgc, d$stand_type, stand_order, zero_thresh = 0.15)
      if (!stat$converged) {
        cat("WARNING: model failed to converge for panel:", spec$origin, "/", spec$label, "\n")
      } else {
        cat("INFO: panel", spec$origin, "/", spec$label, "->", stat$model_type, "\n")
      }
      # Accumulate summary stats for CSV
      summ <- d %>%
        group_by(stand_type) %>%
        summarise(n        = n(),
                  mean_pgc = mean(pgc, na.rm = TRUE),
                  sd_pgc   = sd(pgc,   na.rm = TRUE),
                  se_pgc   = sd_pgc / sqrt(n),
                  .groups  = "drop")

      # Omnibus test fields
      omn      <- if (!is.null(stat$omnibus)) stat$omnibus else
                    list(stat=NA_real_, stat_type=NA_character_, df1=NA_real_, df2=NA_real_, p=NA_real_)

      # Pairwise p-values as named vector (contrast "A-B" -> p)
      pw_named <- if (!is.null(stat$pairwise)) {
        pw <- stat$pairwise
        nms <- gsub(" [/-] ", "-", pw$contrast)
        setNames(round(pw$p.value, 4), nms)
      } else c()

      # Pairwise p-values as a single-row df (same for every stand in this panel)
      pw_wide <- if (length(pw_named) > 0)
        as.data.frame(as.list(setNames(pw_named, paste0("p_", names(pw_named)))))
      else data.frame()

      for (st in stand_order) {
        row_st <- summ[as.character(summ$stand_type) == st, ]
        if (nrow(row_st) == 0) next
        base_row <- data.frame(
          origin          = spec$origin,
          substrate       = spec$label,
          model_type      = stat$model_type,
          converged       = stat$converged,
          omnibus_stat    = omn$stat_type,
          omnibus_value   = round(omn$stat, 3),
          omnibus_df1     = omn$df1,
          omnibus_df2     = omn$df2,
          omnibus_p       = round(omn$p, 4),
          stand_type      = st,
          n               = row_st$n,
          mean_pgc        = round(row_st$mean_pgc, 4),
          sd_pgc          = round(row_st$sd_pgc,   4),
          se_pgc          = round(row_st$se_pgc,   4),
          cld_letter      = if (stat$converged) stat$letters[[st]] else NA_character_
        )
        if (nrow(pw_wide) > 0) base_row <- cbind(base_row, pw_wide)
        csv_rows[[length(csv_rows) + 1]] <- base_row
      }

      #boxplot_panel(d$pgc, d$stand_type, STAND_COLORS, stand_order,
      #              ylab    = if (spec$kind == "all") "Pseudo-genome counts" else "",
      #              main    = spec$label,
      #              letters = if (stat$converged) stat$letters else NULL)
       mean_crossbar_panel(d$pgc, d$stand_type, STAND_COLORS, stand_order,
                            ylab      = if (spec$kind == "all") "Pseudo-genome counts" else "",
                            main      = spec$label,
                            #yaxis_col = ORIGIN_COLORS_V2[spec$origin],
                            letters   = if (stat$converged) stat$letters else NULL,
                            stand_labels = unname(STAND_LABELS[stand_order]))
    }
  }

  dev.off()
  cat("Figure 1 written to", file.path(out_dir, "10_figure1_panels.png"), "\n")

  if (length(csv_rows) > 0) {
    csv_df <- do.call(rbind, csv_rows)
    csv_path <- file.path(out_dir, "10_figure1_summary.csv")
    write.csv(csv_df, csv_path, row.names = FALSE)
    cat("Summary table written to", csv_path, "\n")
  }
}
