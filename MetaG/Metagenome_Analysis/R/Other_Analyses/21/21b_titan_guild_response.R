# Figure 21b: Do fungal guilds, especially saprotrophs, shift along the AM basal area gradient?
# Links the TITAN results (script 21) to the AM basal area effect on CAZymes in Table 17.
#
# Response strength = Spearman rho between a taxon's relative abundance and AM basal area, for
# every taxon TITAN tested (occurrence >= MIN_OCC), not only its indicators, so guilds are not
# compared on taxa selected for a strong response. TITAN indicators are highlighted.
# Guilds come from FungalTraits primary_lifestyle; Agaricomycete saprotrophs are also shown as a
# subset of the saprotroph groups.
#
# Guild tests, both against the spatially constrained null of script 21 (Moran spectral
# randomization of the gradient, which keeps its spatial autocorrelation):
#   mean rho of the guild's taxa (do its taxa tend to rise or fall with AM basal area?), and
#   rho of the guild's total relative abundance (all its OTUs) with AM basal area and with Total
#   CAZy genes per genome (is a guild that shifts with AM basal area also linked to the CAZymes?).
# Relative abundances are shares of fungal ITS reads, not absolute fungal biomass.
# Requires script 21 (TITAN_GRADIENT=am_basal_area) to have run. Outputs to figures/Other_Analyses/21/am_basal_area/

suppressMessages({
  library(dplyr)
  library(stringr)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_spatial.R")

GRADIENT     <- "AM_basal_area_cm2_per_m2"
GRADIENT_LAB <- expression("AM basal area (cm"^2*" m"^-2*")")
MIN_OCC      <- 5
N_SPATIAL    <- 9999
SEED         <- 2026

out_dir <- file.path(FIG_DIR, "21", "am_basal_area")
titan_path <- file.path(out_dir, "21_titan_ITS_all_taxa.csv")
if (!file.exists(titan_path)) stop("Run 21_titan.R with TITAN_GRADIENT=am_basal_area first.")
titan_taxa <- read.csv(titan_path)

GUILD_ORDER <- c("Litter saprotroph", "Wood saprotroph", "Soil saprotroph", "Other saprotroph",
                 "Agaricomycete saprotrophs", "Ectomycorrhizal", "Plant pathogen", "Parasite",
                 "Other", "Unassigned")
SAPROTROPH_GUILDS <- c("Litter saprotroph", "Wood saprotroph", "Soil saprotroph", "Other saprotroph")

guild_group <- function(lifestyle) {
  case_when(
    is.na(lifestyle) | lifestyle == ""                  ~ "Unassigned",
    lifestyle == "litter_saprotroph"                    ~ "Litter saprotroph",
    lifestyle == "wood_saprotroph"                      ~ "Wood saprotroph",
    lifestyle == "soil_saprotroph"                      ~ "Soil saprotroph",
    grepl("saprotroph", lifestyle)                      ~ "Other saprotroph",
    lifestyle == "ectomycorrhizal"                      ~ "Ectomycorrhizal",
    lifestyle == "plant_pathogen"                       ~ "Plant pathogen",
    grepl("parasite", lifestyle)                        ~ "Parasite",
    TRUE                                                ~ "Other"
  )
}

# ── Data ──────────────────────────────────────────────────────────────────────

stake_data <- read_stake_data()
its_long   <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
its_long   <- its_long[its_long$stake %in% stake_data$stake, ]

counts <- tapply(its_long$read_count, list(its_long$stake, its_long$OTU_ID), sum)
counts[is.na(counts)] <- 0
rel    <- counts / rowSums(counts)
stakes <- rownames(rel)
sd     <- stake_data[match(stakes, stake_data$stake), ]
env    <- sd[[GRADIENT]]

otu_info <- its_long[!duplicated(its_long$OTU_ID), c("OTU_ID", "Class", "primary_lifestyle")]
otu_info <- otu_info[match(colnames(rel), otu_info$OTU_ID), ]
otu_info$guild    <- guild_group(otu_info$primary_lifestyle)
otu_info$agarico  <- otu_info$guild %in% SAPROTROPH_GUILDS & otu_info$Class %in% "Agaricomycetes"
in_guild <- function(g) if (g == "Agaricomycete saprotrophs") otu_info$agarico else otu_info$guild == g

tested <- colnames(rel)[colSums(rel > 0) >= MIN_OCC]
stopifnot(setequal(tested, titan_taxa$OTU_ID))

total_cazy <- read_total_cazy_pgc() %>%
  mutate(stake = str_extract(sample, "\\d{2}-\\d{2}")) %>%
  group_by(stake) %>%
  summarise(pgc = mean(pgc), .groups = "drop")
cazy <- total_cazy$pgc[match(stakes, total_cazy$stake)]
stopifnot(all(is.finite(cazy)))

guild_totals <- sapply(GUILD_ORDER, function(g) rowSums(rel[, in_guild(g), drop = FALSE]))
guild_totals <- cbind("All saprotrophs" = rowSums(rel[, otu_info$guild %in% SAPROTROPH_GUILDS, drop = FALSE]),
                      guild_totals)

# ── Spearman correlations and spatial null ────────────────────────────────────

eigenvectors <- spatial_eigenvectors(sd$x, sd$y)
set.seed(SEED)
null_env  <- replicate(N_SPATIAL, spatial_randomize(env, eigenvectors))
null_cazy <- replicate(N_SPATIAL, spatial_randomize(cazy, eigenvectors))

rank_cols <- function(m) apply(m, 2, rank)
taxa_ranks  <- rank_cols(rel[, tested, drop = FALSE])
total_ranks <- rank_cols(guild_totals)

taxon_rho      <- cor(rank(env), taxa_ranks)[1, ]
null_taxon_rho <- cor(rank_cols(null_env), taxa_ranks)
total_rho      <- cor(rank(env), total_ranks)[1, ]
null_total_rho <- cor(rank_cols(null_env), total_ranks)
cazy_rho       <- cor(rank(cazy), total_ranks)[1, ]
null_cazy_rho  <- cor(rank_cols(null_cazy), total_ranks)

two_sided_p <- function(obs, null) (1 + sum(abs(null) >= abs(obs))) / (1 + length(null))

taxon_df <- data.frame(OTU_ID = tested, rho = taxon_rho, mean_rel_abund_pct = 100 * colMeans(rel[, tested]),
                       stringsAsFactors = FALSE) %>%
  left_join(otu_info, by = "OTU_ID") %>%
  left_join(titan_taxa[, c("OTU_ID", "label", "direction", "titan_indicator", "change_point")], by = "OTU_ID")

guild_df <- do.call(rbind, lapply(colnames(guild_totals), function(g) {
  taxa_in <- if (g == "All saprotrophs") taxon_df$guild %in% SAPROTROPH_GUILDS else
    if (g == "Agaricomycete saprotrophs") taxon_df$agarico else taxon_df$guild == g
  null_mean <- if (any(taxa_in)) rowMeans(null_taxon_rho[, taxa_in, drop = FALSE]) else NA
  data.frame(
    guild = g,
    n_taxa_tested     = sum(taxa_in),
    n_decreasers      = sum(taxa_in & taxon_df$titan_indicator & taxon_df$direction == "Z- (decreaser)"),
    n_increasers      = sum(taxa_in & taxon_df$titan_indicator & taxon_df$direction == "Z+ (increaser)"),
    mean_taxon_rho    = if (any(taxa_in)) mean(taxon_df$rho[taxa_in]) else NA,
    p_mean_taxon_rho  = if (any(taxa_in)) two_sided_p(mean(taxon_df$rho[taxa_in]), null_mean) else NA,
    mean_total_rel_abund_pct = 100 * mean(guild_totals[, g]),
    rho_total_vs_gradient    = total_rho[[g]],
    p_total_vs_gradient      = two_sided_p(total_rho[[g]], null_total_rho[, g]),
    rho_total_vs_total_cazy  = cazy_rho[[g]],
    p_total_vs_total_cazy    = two_sided_p(cazy_rho[[g]], null_cazy_rho[, g]),
    stringsAsFactors = FALSE
  )
}))

write.csv(taxon_df, file.path(out_dir, "21b_taxon_response.csv"), row.names = FALSE)
write.csv(guild_df, file.path(out_dir, "21b_guild_response.csv"), row.names = FALSE)
cat("CSVs saved to", out_dir, "\n")
print(guild_df, row.names = FALSE, digits = 3)

# ── Figures ───────────────────────────────────────────────────────────────────

DIR_COLORS <- c("Z- (decreaser)" = "#1a5276", "Z+ (increaser)" = "#7b241c")

# Each tested taxon's rho with AM basal area by guild; size = mean relative abundance.
rows <- GUILD_ORDER[GUILD_ORDER %in% guild_df$guild[guild_df$n_taxa_tested > 0]]
row_y <- setNames(rev(seq_along(rows)), rows)
size_of <- function(pct) 0.5 + 2.5 * sqrt(pct / max(taxon_df$mean_rel_abund_pct))
row_labels <- sprintf("%s (n = %d)", rows, guild_df$n_taxa_tested[match(rows, guild_df$guild)])

open_png(file.path(out_dir, "21b_guild_response_strength.png"), width_px = 1500, height_px = 140 + 90 * length(rows))
minimal_par(mar = c(4.5, 14, 2.5, 15), oma = c(2.5, 0, 0, 0))
plot(NA, xlim = c(-1, 1), ylim = c(0.4, length(rows) + 0.6), yaxt = "n",
     xlab = expression("Spearman " * rho * " with AM basal area"), ylab = "",
     main = "Response of fungal taxa to AM basal area, by guild")
abline(v = 0, col = "gray70", lty = 2)
axis(2, at = row_y, labels = row_labels, tick = FALSE, cex.axis = 0.85)
set.seed(SEED)
for (g in rows) {
  taxa_in <- if (g == "Agaricomycete saprotrophs") taxon_df$agarico else taxon_df$guild == g
  d <- taxon_df[taxa_in, ]
  d <- d[order(d$titan_indicator), ]  # indicators drawn on top
  y <- row_y[[g]] + runif(nrow(d), -0.3, 0.3)
  points(d$rho, y, cex = size_of(d$mean_rel_abund_pct),
         pch = ifelse(d$titan_indicator, 21, 1),
         col = ifelse(d$titan_indicator, DIR_COLORS[d$direction], "gray55"),
         bg  = ifelse(d$titan_indicator, DIR_COLORS[d$direction], NA))
  gd <- guild_df[guild_df$guild == g, ]
  segments(gd$mean_taxon_rho, row_y[[g]] - 0.4, gd$mean_taxon_rho, row_y[[g]] + 0.4, lwd = 3)
  mtext(sprintf("mean %s = %+.2f, p = %.3f", "ρ", gd$mean_taxon_rho, gd$p_mean_taxon_rho),
        side = 4, at = row_y[[g]], las = 1, line = 0.5, cex = 0.8,
        font = if (gd$p_mean_taxon_rho < 0.05) 2 else 1)
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, pt.cex = c(1.3, 1.3, 1.3, NA),
       pch = c(21, 21, 1, NA), lty = c(NA, NA, NA, 1), lwd = c(NA, NA, NA, 3),
       col = c(DIR_COLORS, "gray55", "black"), pt.bg = c(DIR_COLORS, NA, NA),
       legend = c("TITAN decreaser", "TITAN increaser", "Other tested taxa", "Guild mean (p: spatial null)"))
dev.off()

# Guild total relative abundance against AM basal area, colored by stand type.
panel_guilds <- c("All saprotrophs", "Litter saprotroph", "Wood saprotroph", "Soil saprotroph",
                  "Agaricomycete saprotrophs", "Ectomycorrhizal", "Plant pathogen", "Parasite")
n_col <- 4
n_row <- ceiling(length(panel_guilds) / n_col)
open_png(file.path(out_dir, "21b_guild_abundance.png"), width_px = 330 * n_col, height_px = 330 * n_row + 60)
minimal_par(mfrow = c(n_row, n_col), oma = c(3, 0, 0, 0), mar = c(4.5, 4.5, 3, 1))
for (g in panel_guilds) {
  gd <- guild_df[guild_df$guild == g, ]
  plot(env, 100 * guild_totals[, g], pch = 16, col = STAND_COLORS[sd$stand_type],
       xlab = GRADIENT_LAB, ylab = "Relative abundance (% of ITS reads)", cex.main = 0.9,
       main = sprintf("%s\n%s = %+.2f, p = %.3f", g, "ρ", gd$rho_total_vs_gradient, gd$p_total_vs_gradient))
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, pch = 16, col = STAND_COLORS[STAND_ORDER],
       legend = STAND_LABELS[STAND_ORDER])
dev.off()
cat("Figures saved to", out_dir, "\n")
