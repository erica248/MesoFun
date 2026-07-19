# Composite figure: panel (a) model comparison table (script 17) stacked above
# panel (b) gene covariate heatmap (script 14). Saved as PNG and PDF.
# Run after regenerating figures 17 and 14.

suppressMessages(library(magick))
source("R/00_config.R")

for (sub_name in c("with_ash", "without_ash")) {
  out_dir <- file.path(FIG_DIR, "composite_ab")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  html_17 <- file.path(FIG_DIR, "17", sub_name, "17_model_comparison_table.html")
  png_14  <- file.path(FIG_DIR, "14", sub_name, "14_gene_covariate_heatmap.png")

  if (!file.exists(html_17)) { cat("Missing:", html_17, "\n"); next }
  if (!file.exists(png_14))  { cat("Missing:", png_14,  "\n"); next }

  # ── Panel b: heatmap ──────────────────────────────────────────────────────
  fig_b <- image_read(png_14)
  w_b   <- image_info(fig_b)$width

  # ── Panel a: render table at high DPI to match heatmap width ─────────────
  # The table body at vwidth=3200, zoom=3 produces ~2976px (body ≈ 992 CSS px).
  # To match the heatmap at w_b px, use zoom = round(w_b / 992).
  # image_scale() then trims any rounding difference.
  html_raw   <- paste(readLines(html_17, warn = FALSE), collapse = "\n")
  # Remove Bootstrap container max-width so the table fills the full viewport
  css_fix    <- paste0(
    "<style>",
    ".container, .container-fluid { max-width: none !important; width: 100% !important; }",
    "body { margin: 0; padding: 8px 12px; }",
    "table.table { width: 100% !important; }",
    "</style>"
  )
  html_wide  <- sub("</head>", paste0(css_fix, "\n</head>"), html_raw)
  tmp_html   <- tempfile(fileext = ".html")
  writeLines(html_wide, tmp_html, useBytes = TRUE)

  # Estimate native CSS body width from previous render (2976px at zoom=3 → 992px CSS)
  css_body_w <- 992L
  zoom       <- max(1L, round(w_b / css_body_w))
  tmp_png    <- tempfile(fileext = ".png")

  tryCatch(
    webshot2::webshot(
      url      = paste0("file://", normalizePath(tmp_html, mustWork = TRUE)),
      file     = tmp_png,
      vwidth   = 3200L,
      zoom     = zoom,
      delay    = 1.5,
      selector = "body"
    ),
    error = function(e) stop("webshot2 failed: ", conditionMessage(e))
  )

  fig_a <- image_read(tmp_png)
  w_a   <- image_info(fig_a)$width

  # Scale to exactly w_b wide (handles zoom rounding), keep aspect ratio
  if (w_a != w_b)
    fig_a <- image_scale(fig_a, paste0(w_b, "x"))

  # Centre on a white canvas the full w_b wide in case scale left gaps
  h_a   <- image_info(fig_a)$height
  fig_a <- image_extent(fig_a, geometry_size_pixels(w_b, h_a),
                         gravity = "Center", color = "white")

  # ── Panel labels ──────────────────────────────────────────────────────────
  # 24pt bold at 600 dpi ≈ 200px
  lsz    <- 200L
  offset <- "+40+30"
  fig_a  <- image_annotate(fig_a, "a", size = lsz, location = offset,
                            color = "black", weight = 700)
  fig_b  <- image_annotate(fig_b, "b", size = lsz, location = offset,
                            color = "black", weight = 700)

  # ── Stack and save ────────────────────────────────────────────────────────
  composite <- image_append(c(fig_a, fig_b), stack = TRUE)

  stem <- file.path(out_dir, paste0("composite_ab_", sub_name))
  image_write(composite, paste0(stem, ".png"), format = "png")
  image_write(composite, paste0(stem, ".pdf"), format = "pdf")

  cat("Saved", sub_name, "→", stem, "(.png + .pdf)\n")
  unlink(c(tmp_html, tmp_png))
}
