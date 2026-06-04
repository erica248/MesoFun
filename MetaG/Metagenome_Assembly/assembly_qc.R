#!/usr/bin/env Rscript
# assembly_qc.R
# Summarizes metaSPAdes assembly quality and per-contig coverage across samples.
# Reads:  assembly_stats/*_stats.json  (bbstats output)
#         coverage/stats/*_covstats.txt (bbmap output)
# Writes: assembly_qc_summary.csv
#         assembly_qc_plots.pdf

library(dplyr)
library(ggplot2)
library(readr)
library(purrr)
library(tibble)
library(stringr)
library(forcats)
library(jsonlite)

# ── Set path to your assembly output directory ────────────────────────────────
OUTPUT_DIR <- "/projects/standard/kennedyp/shared/projects/ForestGEO/MetaG_Assembled"   # e.g. "/scratch.global/falb0011/metaG_assembly"
# ─────────────────────────────────────────────────────────────────────────────

stopifnot("Set OUTPUT_DIR at the top of this script" = nchar(OUTPUT_DIR) > 0)

# ── 1. Assembly stats from bbstats JSON ───────────────────────────────────────
json_files <- list.files(
  file.path(OUTPUT_DIR, "assembly_stats"),
  pattern = "_stats\\.json$", full.names = TRUE
)
if (length(json_files) == 0) stop("No _stats.json files found in assembly_stats/")

stats <- map_dfr(json_files, function(f) {
  s <- fromJSON(f)
  tibble(
    sample        = basename(f) |> str_remove("_stats\\.json$"),
    n_contigs     = s$contigs,
    total_mbp     = s$contig_bp / 1e6,
    N50_bp        = s$ctg_L50,        # BBTools: L50 field = N50 length in bp
    L50_n         = s$ctg_N50,        # BBTools: N50 field = L50 rank (# contigs)
    max_contig_kb = s$ctg_max   / 1e3,
    gc_pct        = s$gc_avg    * 100
  )
}) |> arrange(desc(N50_bp))

# ── 2. Per-contig coverage from bbmap covstats ────────────────────────────────
cov_files <- list.files(
  file.path(OUTPUT_DIR, "coverage", "stats"),
  pattern = "_covstats\\.txt$", full.names = TRUE
)
if (length(cov_files) == 0) stop("No _covstats.txt files found in coverage/stats/")

cov <- map_dfr(cov_files, function(f) {
  read_tsv(f, comment = "", show_col_types = FALSE) |>
    rename(ID = 1) |>
    transmute(
      sample    = basename(f) |> str_remove("_covstats\\.txt$"),
      ID        = ID,
      Avg_fold  = as.numeric(Avg_fold),
      Length    = as.numeric(Length)
    )
})

cov_summary <- cov |>
  group_by(sample) |>
  summarise(
    mean_cov          = round(mean(Avg_fold,    na.rm = TRUE), 2),
    median_cov        = round(median(Avg_fold,  na.rm = TRUE), 2),
    pct_contigs_cov   = round(mean(Avg_fold > 0, na.rm = TRUE) * 100, 1),
    .groups = "drop"
  )

# ── 3. Summary table ──────────────────────────────────────────────────────────
summary_df <- stats |> left_join(cov_summary, by = "sample")

out_csv <- file.path(OUTPUT_DIR, "assembly_qc_summary.csv")
write_csv(summary_df, out_csv)
cat("\nAssembly QC Summary:\n")
print(summary_df, n = Inf)
cat("\nSummary written to:", out_csv, "\n")

# ── 4. Plots ──────────────────────────────────────────────────────────────────
sample_order <- stats$sample   # ordered by N50 throughout

out_pdf <- file.path(OUTPUT_DIR, "assembly_qc_plots.pdf")
pdf(out_pdf, width = 10, height = 6)

theme_set(theme_bw(base_size = 11))

# -- Plot 1: N50 ---------------------------------------------------------------
p1 <- ggplot(stats, aes(x = fct_reorder(sample, N50_bp), y = N50_bp)) +
  geom_col(fill = "#4477AA") +
  coord_flip() +
  labs(x = NULL, y = "N50 (bp)", title = "Assembly N50 per Sample")
print(p1)

# -- Plot 2: Total assembled bases ---------------------------------------------
p2 <- ggplot(stats, aes(x = fct_reorder(sample, N50_bp), y = total_mbp)) +
  geom_col(fill = "#66CCEE") +
  coord_flip() +
  labs(x = NULL, y = "Total assembly size (Mbp)", title = "Total Assembled Bases per Sample")
print(p2)

# -- Plot 3: Number of contigs -------------------------------------------------
p3 <- ggplot(stats, aes(x = fct_reorder(sample, N50_bp), y = n_contigs / 1e3)) +
  geom_col(fill = "#228833") +
  coord_flip() +
  labs(x = NULL, y = "Contigs (thousands)", title = "Number of Contigs per Sample")
print(p3)

# -- Plot 4: Coverage distribution per sample (violin) ------------------------
# Subsample to keep plotting fast with many contigs
cov_plot <- cov |>
  filter(Avg_fold > 0) |>
  group_by(sample) |>
  slice_sample(prop = 1) |>   # random shuffle within each group
  slice_head(n = 5000) |>     # cap at 5000 per group
  ungroup() |>
  mutate(sample = factor(sample, levels = rev(sample_order)))

p4 <- ggplot(cov_plot, aes(x = sample, y = Avg_fold)) +
  geom_violin(fill = "#AA3377", alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.08, outlier.shape = NA, fill = "white", alpha = 0.8) +
  scale_y_log10(labels = scales::label_comma()) +
  coord_flip() +
  labs(x = NULL, y = "Coverage depth (log10)", title = "Per-contig Coverage Distribution")
print(p4)

# -- Plot 5: Contig length vs. coverage ----------------------------------------
cov_scatter <- cov |>
  filter(Avg_fold > 0, Length >= 500) |>
  group_by(sample) |>
  slice_sample(prop = 1) |>   # random shuffle within each group
  slice_head(n = 3000) |>     # cap at 3000 per group
  ungroup()

p5 <- ggplot(cov_scatter, aes(x = Length, y = Avg_fold, color = sample)) +
  geom_point(alpha = 0.25, size = 0.7) +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_log10(labels = scales::label_comma()) +
  scale_color_viridis_d(option = "turbo") +
  labs(
    x     = "Contig length (bp)",
    y     = "Coverage depth",
    color = "Sample",
    title = "Contig Length vs. Coverage (subsampled)"
  ) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 2)))
print(p5)

dev.off()
cat("Plots written to:", out_pdf, "\n")
