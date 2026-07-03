# Differential abundance of CAZy families across stand types. Base R graphics.
#   1. DESeq2 (~ stand_type design) with all pairwise contrasts among the 4 stand types.
#   2. PERMANOVA (vegan::adonis2, Bray-Curtis) as a global, assumption-light complement
#      given small per-group sample sizes (~9-10).
#   3. Heatmap of the top differential families (rows: origin/compound annotated,
#      columns: samples annotated by stand_type), row z-scored.

suppressMessages({
  library(tidyverse)
  library(DESeq2)
  library(vegan)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))
category_lut <- cazy_long %>% distinct(family, family_base, origin, compound)

mat_wide <- cazy_long %>%
  select(sample, family, count) %>%
  pivot_wider(names_from = sample, values_from = count, values_fill = 0) %>%
  column_to_rownames("family") %>%
  round() %>%
  as.matrix()
storage.mode(mat_wide) <- "integer"

sample_meta <- cazy_long %>%
  distinct(sample, stand_type) %>%
  arrange(match(sample, colnames(mat_wide))) %>%
  column_to_rownames("sample")
sample_meta$stand_type <- factor(sample_meta$stand_type, levels = STAND_ORDER)

# drop families with essentially no signal (all-zero or single nonzero sample)
keep <- rowSums(mat_wide > 0) >= 3
mat_wide <- mat_wide[keep, ]
cat("Testing", nrow(mat_wide), "families (dropped", sum(!keep), "with <3 nonzero samples)\n")

# --- 1. DESeq2 ---
dds <- DESeqDataSetFromMatrix(countData = mat_wide, colData = sample_meta, design = ~ stand_type)
# sparse CAZy family counts have at least one zero per family, which breaks the
# default median-ratio size factor estimator; "poscounts" is DESeq2's recommended
# fix for sparse/metagenomic count matrices.
dds <- DESeq(dds, sfType = "poscounts")

stand_levels <- levels(sample_meta$stand_type)
pairs <- combn(stand_levels, 2, simplify = FALSE)

deseq_results <- map_dfr(pairs, function(p) {
  res <- results(dds, contrast = c("stand_type", p[1], p[2])) %>%
    as.data.frame() %>%
    rownames_to_column("family") %>%
    mutate(contrast = paste(p[1], "vs", p[2]))
  res
}) %>%
  left_join(category_lut, by = "family") %>%
  arrange(padj)

write_csv(deseq_results, file.path(FIG_DIR, "05_deseq2_pairwise_results.csv"))

sig_results <- deseq_results %>% filter(!is.na(padj), padj < 0.05)
cat("DESeq2: ", nrow(sig_results), "family x contrast combinations with padj < 0.05\n")
print(sig_results %>% select(family, origin, compound, contrast, log2FoldChange, padj))

# --- 2. PERMANOVA (global stand_type effect, Bray-Curtis) ---
bray_dist <- vegdist(t(mat_wide), method = "bray")
permanova <- adonis2(bray_dist ~ stand_type, data = sample_meta, permutations = 999)
print(permanova)
capture.output(permanova, file = file.path(FIG_DIR, "05_permanova_results.txt"))

# --- 3. Heatmap of top differential families ---
top_families <- sig_results %>%
  distinct(family) %>%
  slice_head(n = 30) %>%
  pull(family)

if (length(top_families) == 0) {
  top_families <- deseq_results %>% distinct(family, padj) %>% arrange(padj) %>% slice_head(n = 20) %>% pull(family)
  cat("No families significant at padj<0.05; heatmap shows top 20 by smallest padj instead.\n")
}

vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
mat_vsd <- assay(vsd)[top_families, , drop = FALSE]
mat_z <- t(scale(t(mat_vsd)))  # row z-score, matches pheatmap's scale = "row"

row_anno <- category_lut %>%
  filter(family %in% top_families) %>%
  distinct(family, origin, compound)
row_anno <- row_anno[match(rownames(mat_z), row_anno$family), ]

col_order <- order(sample_meta[colnames(mat_z), "stand_type"])
mat_z <- mat_z[, col_order, drop = FALSE]
col_stand <- sample_meta[colnames(mat_z), "stand_type"]

n <- nrow(mat_z); m <- ncol(mat_z)
diverging_palette <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
col_fun <- make_col_fun(mat_z, diverging_palette)

open_png(file.path(FIG_DIR, "05_top_differential_heatmap.png"), width_px = 1400, height_px = 1300)
layout(matrix(c(0, 0, 1, 0, 0,
                 2, 3, 4, 5, 6), nrow = 2, byrow = TRUE),
       heights = c(0.08, 0.92), widths = c(0.05, 0.05, 0.55, 0.04, 0.31))

# column annotation strip (stand_type per sample)
par(mar = c(0.2, 0.5, 3, 0.5))
plot(NA, xlim = c(0, m), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
rect(0:(m - 1), 0, 1:m, 1, col = STAND_COLORS[as.character(col_stand)], border = NA)
title(main = "Top differential CAZy families (VST, row z-scored)", cex.main = 1, line = 1.2)

# row annotation strips: origin, compound
par(mar = c(5, 0.2, 0.2, 0.2))
plot(NA, xlim = c(0, 1), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
rect(0, n - seq_len(n), 1, n - seq_len(n) + 1, col = ORIGIN_COLORS[row_anno$origin], border = NA)

par(mar = c(5, 0.2, 0.2, 0.2))
plot(NA, xlim = c(0, 1), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
rect(0, n - seq_len(n), 1, n - seq_len(n) + 1, col = COMPOUND_COLORS[row_anno$compound], border = NA)

# main heatmap
par(mar = c(5, 0.2, 0.2, 0.2))
plot(NA, xlim = c(0, m), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
for (i in seq_len(n)) {
  rect(0:(m - 1), n - i, 1:m, n - i + 1, col = col_fun(mat_z[i, ]), border = NA)
}

# row labels
par(mar = c(5, 0.2, 0.2, 0.2))
plot(NA, xlim = c(0, 1), ylim = c(0, n), axes = FALSE, xlab = "", ylab = "")
text(x = 0, y = n - seq_len(n) + 0.5, labels = rownames(mat_z), adj = c(0, 0.5), cex = 0.7, xpd = NA)

# legends
par(mar = c(5, 1, 1, 1))
plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
legend(x = 0, y = 1.0, title = "Row z-score",
       legend = round(seq(min(mat_z), max(mat_z), length.out = 5), 1),
       fill = diverging_palette[round(seq(1, length(diverging_palette), length.out = 5))],
       bty = "n", cex = 0.7, border = NA, xpd = NA)
legend(x = 0, y = 0.62, title = "origin", legend = names(ORIGIN_COLORS), fill = ORIGIN_COLORS,
       bty = "n", cex = 0.7, border = NA, xpd = NA)
legend(x = 0, y = 0.42, title = "compound", legend = names(COMPOUND_COLORS), fill = COMPOUND_COLORS,
       bty = "n", cex = 0.7, border = NA, xpd = NA)
legend(x = 0, y = 0.12, title = "stand_type", legend = STAND_ORDER, fill = STAND_COLORS[STAND_ORDER],
       bty = "n", cex = 0.7, border = NA, xpd = NA)
dev.off()

cat("Differential abundance results written to", FIG_DIR, "\n")
