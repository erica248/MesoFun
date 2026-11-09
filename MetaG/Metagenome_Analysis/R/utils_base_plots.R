# Shared base-R plotting helpers: minimal theme (no gridlines, no boxed border),
# confidence ellipses, and a manually-ordered (non-clustered) annotated heatmap.

# Open a PNG device sized in inches (width_px/height_px are reference pixel sizes
# at 150 ppi) so that bumping plot_resolution doesn't blow up text/line size relative
# to the canvas the way fixed-pixel width/height + higher res would.
open_png <- function(path, width_px, height_px, res = plot_resolution) {
  png(path, width = width_px / 150, height = height_px / 150, units = "in", res = res)
}

# Apply the minimal theme: axis lines only (no full box), no gridlines (base R
# doesn't draw any by default), small inward tick marks, horizontal axis labels.
minimal_par <- function(...) {
  par(bty = "l", las = 1, mgp = c(2.2, 0.6, 0), tcl = -0.3, ...)
}

# Draw a 95%-style normal confidence ellipse around 2D points (mirrors
# ggplot2::stat_ellipse with type = "t" closely enough for exploratory NMDS plots).
draw_ellipse <- function(xy, level = 0.95, col = "black", lwd = 1.5, npoints = 100) {
  xy <- as.matrix(xy)
  if (nrow(xy) < 4) return(invisible(NULL))
  center  <- colMeans(xy)
  cov_mat <- cov(xy)
  chi2    <- qchisq(level, df = 2)
  ev      <- eigen(cov_mat)
  theta   <- seq(0, 2 * pi, length.out = npoints)
  circle  <- cbind(cos(theta), sin(theta)) * sqrt(chi2)
  ell     <- circle %*% diag(sqrt(pmax(ev$values, 0))) %*% t(ev$vectors)
  ell     <- sweep(ell, 2, center, "+")
  lines(ell, col = col, lwd = lwd)
}

# Boxplot + jittered points for one group of stand types, with rotated x labels
# (drawn manually since boxplot()'s auto labels can clip in narrow panels).
box_panel <- function(values, groups, col_lookup, stand_order, ylab = "", main = "") {
  groups <- factor(groups, levels = stand_order)
  boxplot(values ~ groups, outline = FALSE, col = col_lookup[stand_order],
          ylab = ylab, main = main, cex.main = 0.95, names = rep("", length(stand_order)),
          xlab = "", xlim = c(0.5, length(stand_order) + 0.5))
  stripchart(values ~ groups, vertical = TRUE, method = "jitter", jitter = 0.15,
             pch = 16, col = "gray30", cex = 0.6, add = TRUE)
  text(x = seq_along(stand_order), y = par("usr")[3] - 0.04 * diff(par("usr")[3:4]),
       labels = STAND_LABELS[stand_order], srt = 30, adj = c(1, 1), xpd = NA, cex = 0.75)
}

# Mean-rectangle panel: a filled polygon rectangle centered at the group mean,
# with jittered raw points and optional significance letters above each group.
# bar_height defaults to 2.5% of the data range; set explicitly to override.
mean_crossbar_panel <- function(values, groups, col_lookup, stand_order, ylab = "", main = "",
                                 main_col = "black", yaxis_col = "black",
                                 letters = NULL, bar_width = 0.7, bar_height = NULL,
                                 stand_labels = STAND_LABELS[stand_order]) {
  groups <- factor(groups, levels = stand_order)
  means  <- sapply(stand_order, function(g) mean(values[groups == g], na.rm = TRUE))
  x_pos  <- seq_along(stand_order)

  yrange <- range(values, na.rm = TRUE)
  ypad   <- diff(yrange) * 0.18 + 1e-9
  ylim   <- c(yrange[1] - ypad * 0.3, yrange[2] + ypad)

  if (is.null(bar_height)) bar_height <- diff(yrange) * 0.042

  plot(NA, xlim = c(0.4, length(stand_order) + 0.6), ylim = ylim,
       axes = FALSE, xlab = "", ylab = "", main = main, cex.main = 0.85,
       col.main = main_col)
  axis(2, cex.axis = 0.7, col = yaxis_col, col.axis = yaxis_col, col.ticks = yaxis_col)
  title(ylab = ylab, col.lab = yaxis_col)
  axis(1, at = x_pos, labels = stand_labels, gap.axis = 0,
       lwd = 1, lwd.ticks = 0.8, cex.axis = 0.68, mgp = c(3, 0.45, 0))
  box(bty="o")
  for (i in seq_along(x_pos)) {
    pts <- values[groups == stand_order[i]]
    points(i + runif(length(pts), -0.15, 0.15), pts, pch = 16, col = adjustcolor(col_lookup[stand_order[i]], alpha.f=0.4), cex = 0.6)
    m <- means[i]
    polygon(c(i - bar_width/2, i + bar_width/2, i + bar_width/2, i - bar_width/2),
            c(m - bar_height/2, m - bar_height/2, m + bar_height/2, m + bar_height/2),
            col = adjustcolor(col_lookup[stand_order[i]], alpha.f=0.9), border = NA)
  }

  if (!is.null(letters)) {
    text(x = x_pos, y = ylim[2] * 0.97, labels = letters[stand_order], cex = 0.8, font = 2)
  }
  invisible(x_pos)
}

# Boxplot panel with stand-colored fills, jittered points, and optional CLD letters.
# Same signature as mean_crossbar_panel so it can be used as a drop-in replacement.
boxplot_panel <- function(values, groups, col_lookup, stand_order, ylab = "", main = "",
                           main_col = "black", yaxis_col = "black",
                           letters = NULL, stand_labels = STAND_LABELS[stand_order]) {
  groups <- factor(groups, levels = stand_order)
  x_pos  <- seq_along(stand_order)

  yrange <- range(values, na.rm = TRUE)
  ypad   <- diff(yrange) * 0.18 + 1e-9
  ylim   <- c(yrange[1] - ypad * 0.3, yrange[2] + ypad)

  boxplot(values ~ groups,
          outline  = FALSE,
          col      = adjustcolor(col_lookup[stand_order], alpha.f = 0.35),
          border   = col_lookup[stand_order],
          ylim     = ylim,
          axes     = FALSE,
          xlab     = "", ylab = "",
          main     = main, cex.main = 0.85, col.main = main_col,
          names    = rep("", length(stand_order)),
          lwd      = 1.2, whisklty = 1)

  axis(2, cex.axis = 0.7, col = yaxis_col, col.axis = yaxis_col, col.ticks = yaxis_col)
  title(ylab = ylab, col.lab = yaxis_col)
  axis(1, at = x_pos, labels = stand_labels, gap.axis = 0,
       lwd = 1, lwd.ticks = 0.8, cex.axis = 0.68, mgp = c(3, 0.45, 0))
  box(bty = "o")

  for (i in seq_along(stand_order)) {
    pts <- values[groups == stand_order[i]]
    points(i + runif(length(pts), -0.15, 0.15), pts,
           pch = 16, col = adjustcolor(col_lookup[stand_order[i]], alpha.f = 0.5), cex = 0.6)
  }

  if (!is.null(letters)) {
    text(x = x_pos, y = ylim[2] * 0.97, labels = letters[stand_order], cex = 0.8, font = 2)
  }
  invisible(x_pos)
}

# Continuous color scale: maps numeric values to colors from a palette.
make_col_fun <- function(values, palette = colorRampPalette(c("white", "steelblue", "darkblue"))(100)) {
  rng <- range(values, na.rm = TRUE)
  function(x) {
    if (diff(rng) == 0) return(rep(palette[1], length(x)))
    idx <- round((x - rng[1]) / diff(rng) * (length(palette) - 1)) + 1
    idx <- pmin(pmax(idx, 1), length(palette))
    palette[idx]
  }
}

# Draw a vertical color-scale legend strip with min/max labels.
draw_color_legend <- function(palette, value_range, title = "") {
  n <- length(palette)
  plot(NA, xlim = c(0, 1), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  rect(0, seq_len(n) - 1, 1, seq_len(n), col = palette, border = NA)
  axis(4, at = c(0.5, n - 0.5), labels = round(value_range, 2), tick = FALSE, las = 1, cex.axis = 0.8)
  mtext(title, side = 3, line = 0.5, cex = 0.8, adj = 0)
}

# Choose black or white text for legibility against a given fill color.
text_contrast_color <- function(hex) {
  rgb_mat <- col2rgb(hex) / 255
  lum <- 0.299 * rgb_mat[1, ] + 0.587 * rgb_mat[2, ] + 0.114 * rgb_mat[3, ]
  ifelse(lum > 0.5, "black", "white")
}

# Manually-ordered annotated heatmap (no clustering/dendrograms — row order is
# whatever order `mat` is already in, e.g. grouped by origin then compound).
#
#   mat               numeric matrix, rows = features (pre-ordered), cols = samples/groups
#   row_groups        data.frame with one row per mat row (same order), one column per
#                      annotation (e.g. origin, compound)
#   group_colors      named list, one element per row_groups column, each a named color
#                      vector keyed by category value
#   col_palette       palette for the main heatmap color scale
#   value_label       label for the color-scale legend
#   cell_labels       optional character matrix, same dim as mat, overlaid as text per
#                      cell (e.g. compact-letter-display significance groups); blank/NA
#                      entries are skipped. Text color auto-contrasts against the cell fill.
base_annotated_heatmap <- function(mat, row_groups, group_colors,
                                    col_palette = colorRampPalette(c("white", "steelblue", "darkblue"))(100),
                                    value_label = "Value", main = "",
                                    cex_row = 0.7, cex_col = 0.9,
                                    cell_labels = NULL, cell_label_cex = 0.6) {
  n <- nrow(mat); m <- ncol(mat)
  n_annot <- ncol(row_groups)
  col_fun <- make_col_fun(mat, col_palette)

  strip_width <- 0.06
  layout(matrix(seq_len(n_annot + 2), nrow = 1),
         widths = c(rep(strip_width, n_annot), 0.62, 0.18))
  par(mar = c(5, 0.2, 6, 0.2))

  # --- annotation strips ---
  for (a in seq_len(n_annot)) {
    vals <- row_groups[[a]]
    cols <- group_colors[[names(row_groups)[a]]][vals]
    plot(NA, xlim = c(0, 1), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
    rect(0, n - seq_len(n), 1, n - seq_len(n) + 1, col = cols, border = NA)
    text(x = 0.5, y = n + 0.02 * n, labels = names(row_groups)[a], srt = 45, adj = c(0, 0), xpd = NA, cex = 0.7)
  }

  # --- main heatmap ---
  par(mar = c(5, 0.5, 6, 4))
  plot(NA, xlim = c(0, m), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i", main = main)
  for (i in seq_len(n)) {
    cell_cols <- col_fun(mat[i, ])
    rect(0:(m - 1), n - i, 1:m, n - i + 1, col = cell_cols, border = "white", lwd = 0.5)
    if (!is.null(cell_labels)) {
      labs <- cell_labels[i, ]
      has_lab <- !is.na(labs) & nzchar(labs)
      if (any(has_lab)) {
        text(x = which(has_lab) - 0.5, y = n - i + 0.5, labels = labs[has_lab],
             col = text_contrast_color(cell_cols[has_lab]), cex = cell_label_cex)
      }
    }
  }
  axis(1, at = seq_len(m) - 0.5, labels = colnames(mat), tick = FALSE, cex.axis = cex_col, las = 2)
  axis(4, at = n - seq_len(n) + 0.5, labels = rownames(mat), tick = FALSE, cex.axis = cex_row, las = 1)

  # --- legends: color scale + category legends, stacked with size-aware spacing ---
  par(mar = c(5, 1, 3, 1))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  line_h <- 1 / (6 + sum(vapply(seq_len(n_annot), function(a) length(group_colors[[names(row_groups)[a]]]) + 2, numeric(1))))
  y_cursor <- 1
  legend(x = 0, y = y_cursor, title = value_label,
         legend = round(seq(min(mat), max(mat), length.out = 5), 2),
         fill = col_palette[round(seq(1, length(col_palette), length.out = 5))],
         bty = "n", cex = 0.75, border = NA, xpd = NA)
  y_cursor <- y_cursor - line_h * 7
  for (a in seq_len(n_annot)) {
    gc <- group_colors[[names(row_groups)[a]]]
    legend(x = 0, y = y_cursor, title = names(row_groups)[a],
           legend = names(gc), fill = gc, bty = "n", cex = 0.7, border = NA, xpd = NA)
    y_cursor <- y_cursor - line_h * (length(gc) + 2)
  }
  if (!is.null(cell_labels)) {
    mtext("Letters: Dunn's post-hoc (BH-adjusted); shared letter = not significantly\ndifferent. Shown only where Kruskal-Wallis padj < 0.05.",
          side = 1, line = 2, cex = 0.55, adj = 0, xpd = NA)
  }
}
