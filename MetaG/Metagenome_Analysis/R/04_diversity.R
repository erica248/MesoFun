# Alpha diversity (overall and within each degradation category) and
# community-level ordination (NMDS) of CAZyme families across stand types. Base R graphics.
# Diversity indices use raw counts directly (Shannon/Simpson are scale-invariant
# to normalization, since vegan computes proportions internally).

library(dplyr)
library(tidyr)
library(purrr)
library(vegan)
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_long <- readRDS(PATH_CAZY_LONG_RDS) %>%
  mutate(stand_type = factor(stand_type, levels = STAND_ORDER))

to_wide_matrix <- function(df) {
  wide <- df %>%
    select(sample, family, count) %>%
    pivot_wider(names_from = family, values_from = count, values_fill = 0)
  mat <- as.matrix(wide[, -1, drop = FALSE])
  rownames(mat) <- wide$sample
  mat
}

sample_meta <- cazy_long %>% distinct(sample, stand_type)

# --- overall alpha diversity ---
mat_all <- to_wide_matrix(cazy_long)
div_all <- tibble(
  sample = rownames(mat_all),
  shannon = diversity(mat_all, index = "shannon"),
  simpson = diversity(mat_all, index = "simpson")
) %>% left_join(sample_meta, by = "sample") %>%
  mutate(category = "All CAZy families")

# --- within-category alpha diversity (biomass-degradation compounds only) ---
degr <- cazy_long %>% filter(origin != "Unclassified/other")

div_by_compound <- degr %>%
  group_split(compound) %>%
  map_dfr(function(d) {
    mat <- to_wide_matrix(d)
    tibble(
      sample = rownames(mat),
      shannon = diversity(mat, index = "shannon"),
      simpson = diversity(mat, index = "simpson"),
      category = unique(d$compound)
    )
  }) %>%
  left_join(sample_meta, by = "sample")

div_combined <- bind_rows(div_all, div_by_compound)

# Kruskal-Wallis test of stand_type effect on Shannon diversity, per category
kw_results <- div_combined %>%
  group_by(category) %>%
  summarise(kw_p = tryCatch(kruskal.test(shannon ~ stand_type)$p.value, error = function(e) NA_real_),
            .groups = "drop")
write.csv(kw_results, file.path(FIG_DIR, "04_diversity_kruskal_pvalues.csv"), row.names = FALSE)
cat("Kruskal-Wallis p-values (Shannon ~ stand_type) by category:\n")
print(kw_results)

category_order <- c("All CAZy families", "cellulose", "hemicellulose", "lignin", "chitin", "glucans", "peptidoglycan")
category_order <- intersect(category_order, unique(div_combined$category))

open_png(file.path(FIG_DIR, "04_diversity_by_category.png"), width_px = 1200, height_px = 900)
minimal_par(mfrow = c(3, 3), mar = c(5, 4.5, 2.5, 1.5))
for (cat in category_order) {
  d <- div_combined %>% filter(category == cat)
  box_panel(d$shannon, d$stand_type, STAND_COLORS, STAND_ORDER, ylab = "Shannon diversity", main = cat)
}
dev.off()

# --- NMDS ordination (Bray-Curtis), all families ---
set.seed(42)
nmds_all <- metaMDS(mat_all, distance = "bray", trace = FALSE)
nmds_scores_all <- as_tibble(scores(nmds_all, display = "sites"), rownames = "sample") %>%
  left_join(sample_meta, by = "sample")

plot_nmds <- function(scores, stress, title) {
  plot(scores$NMDS1, scores$NMDS2, col = as.character(STAND_COLORS[as.character(scores$stand_type)]),
       pch = 16, cex = 1.3, xlab = "NMDS1", ylab = "NMDS2",
       main = paste0(title, "\n(stress=", round(stress, 3), ")"), cex.main = 0.85)
  for (st in STAND_ORDER) {
    xy <- scores[scores$stand_type == st, c("NMDS1", "NMDS2")]
    draw_ellipse(xy, col = as.character(STAND_COLORS[st]))
  }
  legend("topright", legend = STAND_ORDER, col = STAND_COLORS[STAND_ORDER], pch = 16, bty = "n", cex = 0.8)
}

open_png(file.path(FIG_DIR, "04_nmds_all_families.png"), width_px = 700, height_px = 600)
minimal_par(mar = c(4, 4, 4, 1))
plot_nmds(nmds_scores_all, nmds_all$stress, "NMDS of CAZy family composition (Bray-Curtis)")
dev.off()

# --- NMDS restricted to biomass-degradation families only ---
mat_degr <- to_wide_matrix(degr)
nmds_degr <- metaMDS(mat_degr, distance = "bray", trace = FALSE)
nmds_scores_degr <- as_tibble(scores(nmds_degr, display = "sites"), rownames = "sample") %>%
  left_join(sample_meta, by = "sample")

open_png(file.path(FIG_DIR, "04_nmds_degradation_families.png"), width_px = 850, height_px = 600)
minimal_par(mar = c(4, 4, 4, 1))
plot_nmds(nmds_scores_degr, nmds_degr$stress, "NMDS of biomass-degradation families (Bray-Curtis)")
dev.off()

cat("Diversity figures and results written to", FIG_DIR, "\n")
