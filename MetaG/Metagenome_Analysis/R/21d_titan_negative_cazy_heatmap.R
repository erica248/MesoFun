# Figure 21d: Do the taxa that decline with AM basal area track CAZyme categories?
# Rows: ITS OTUs that TITAN identified as negative responders (Z-) to AM basal area (script 21).
# Columns: the Table 17 CAZy responses (genes per genome, fungal reads); Peptidoglycan is the
# only Bacterial Biomass substrate, so the two are one column.
# Left heatmap: Spearman rho. Right: partial Spearman rho controlling for AM basal area (residuals
# of ranks), because these taxa were selected for tracking AM basal area, which also predicts the
# CAZymes; raw rho is partly inherited from that shared gradient.
# p-values use the spatially constrained null (Moran spectral randomization of each CAZy response,
# or of its residuals for partial rho); BH across all cells of a heatmap.
# Requires script 21 (TITAN_GRADIENT=am_basal_area) to have run. Outputs to figures/Other_Analyses/21/am_basal_area/

suppressMessages(library(dplyr))
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_spatial.R")

GRADIENT      <- "AM_basal_area_cm2_per_m2"
DIRECTION     <- "Z- (decreaser)"
MIN_BOOTSTRAP <- 80
N_SPATIAL     <- 9999
SEED          <- 2026
ALPHA         <- 0.05

out_dir    <- file.path(FIG_DIR, "21", "am_basal_area")
titan_path <- file.path(out_dir, "21_titan_ITS_all_taxa.csv")
if (!file.exists(titan_path)) stop("Run 21_titan.R with TITAN_GRADIENT=am_basal_area first.")

RESPONSE_DEFS <- list(
  list(name = "Total CAZy",        origin = NULL,                substrate = NULL,            section = "Total"),
  list(name = "Plant biomass",     origin = "Plant Biomass",     substrate = NULL,            section = "Origin"),
  list(name = "Fungal biomass",    origin = "Fungal Biomass",    substrate = NULL,            section = "Origin"),
  list(name = "Bacterial biomass\n(peptidoglycan)", origin = "Bacterial Biomass", substrate = NULL, section = "Origin"),
  list(name = "Cellulose",         origin = "Plant Biomass",     substrate = "Cellulose",     section = "Substrate"),
  list(name = "Hemicellulose",     origin = "Plant Biomass",     substrate = "Hemicellulose", section = "Substrate"),
  list(name = "Lignin",            origin = "Plant Biomass",     substrate = "Lignin",        section = "Substrate"),
  list(name = "Chitin",            origin = "Fungal Biomass",    substrate = "Chitin",        section = "Substrate"),
  list(name = "Glucans",           origin = "Fungal Biomass",    substrate = "Glucans",       section = "Substrate")
)
TRAIT_ORDER <- c("Litter saprotroph", "Wood saprotroph", "Soil saprotroph", "Unspecified saprotroph",
                 "Ectomycorrhizal", "Plant pathogen", "Animal parasite", "Mycoparasite", "Other", "Unknown")
HEAT_COLORS <- colorRampPalette(c("#0571b0", "#92c5de", "#f7f7f7", "#f4a582", "#ca0020"))(201)

agg_pgc <- function(data, filter_origin = NULL, filter_substrate = NULL) {
  # Total CAZy counts every family, whatever the CAZyme substrate scope in 00_config.R.
  if (is.null(filter_origin) && is.null(filter_substrate)) {
    return(data %>% distinct(sample, stand_type) %>% left_join(read_total_cazy_pgc(), by = "sample"))
  }
  d <- data
  if (!is.null(filter_origin))    d <- d[d$origin    == filter_origin,    ]
  if (!is.null(filter_substrate)) d <- d[d$substrate == filter_substrate, ]
  d <- unique(d[, c("sample", "family", "stand_type", "count", "orthodb_geo_mean")])
  d %>%
    group_by(sample, stand_type) %>%
    summarise(pgc = sum(count) / first(orthodb_geo_mean), .groups = "drop")
}

# ── Data ──────────────────────────────────────────────────────────────────────

stake_data <- read_stake_data()

taxa <- read.csv(titan_path)
taxa <- taxa[taxa$titan_indicator & taxa$direction == DIRECTION, ]

its_long <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
its_long <- its_long[its_long$stake %in% stake_data$stake, ]
tax <- its_long[!duplicated(its_long$OTU_ID), c("OTU_ID", "primary_lifestyle")]
lifestyle <- tax$primary_lifestyle[match(taxa$OTU_ID, tax$OTU_ID)]
taxa$trait <- ifelse(is.na(lifestyle) | lifestyle == "", "Unknown",
                     paste0(toupper(substr(lifestyle, 1, 1)), gsub("_", " ", substring(lifestyle, 2))))
taxa$trait[!taxa$trait %in% TRAIT_ORDER] <- "Other"
taxa$display <- ifelse(grepl("_gen_Incertae_sedis", taxa$label),
                       paste(sub("_gen_Incertae_sedis.*", "", taxa$label), "(incertae sedis)"), taxa$label)
taxa$italic  <- !grepl("\\(", taxa$display) & taxa$display != "Unassigned"
taxa <- taxa[order(match(taxa$trait, TRAIT_ORDER), taxa$change_point), ]

counts <- tapply(its_long$read_count, list(its_long$stake, its_long$OTU_ID), sum)
counts[is.na(counts)] <- 0
rel <- (counts / rowSums(counts))[, taxa$OTU_ID, drop = FALSE]
stakes <- rownames(rel)
sd <- stake_data[match(stakes, stake_data$stake), ]

cazy_long_v2 <- readRDS(PATH_CAZY_LONG_V2_RDS) %>% filter(stand_type %in% STAND_ORDER)
cazy <- sapply(RESPONSE_DEFS, function(rd) {
  d <- agg_pgc(cazy_long_v2, rd$origin, rd$substrate)
  d$stake <- sub(".*?([0-9]{2}-[0-9]{2}).*", "\\1", d$sample)
  d <- d %>% group_by(stake) %>% summarise(pgc = mean(pgc), .groups = "drop")
  d$pgc[match(stakes, d$stake)]
})
colnames(cazy) <- vapply(RESPONSE_DEFS, `[[`, character(1), "name")
stopifnot(all(is.finite(cazy)))

# ── Raw and partial Spearman rho, with spatial null ───────────────────────────

rank_cols <- function(m) apply(m, 2, rank)
r_env  <- rank(sd[[GRADIENT]])
r_taxa <- rank_cols(rel)
r_cazy <- rank_cols(cazy)
res_taxa <- residuals(lm(r_taxa ~ r_env))
res_cazy <- residuals(lm(r_cazy ~ r_env))

eigenvectors <- spatial_eigenvectors(sd$x, sd$y)
set.seed(SEED)

# Null rho for one CAZy column against every taxon: N_SPATIAL x taxa.
spatial_p <- function(obs, cazy_vec, taxa_mat, rank_null) {
  null <- replicate(N_SPATIAL, spatial_randomize(cazy_vec, eigenvectors))
  if (rank_null) null <- rank_cols(null)
  null_rho <- cor(null, taxa_mat)
  (1 + colSums(abs(null_rho) >= rep(abs(obs), each = N_SPATIAL))) / (1 + N_SPATIAL)
}

rho_raw     <- cor(r_taxa, r_cazy)
rho_partial <- cor(res_taxa, res_cazy)
p_raw       <- sapply(seq_len(ncol(cazy)), function(j) spatial_p(rho_raw[, j], cazy[, j], r_taxa, TRUE))
p_partial   <- sapply(seq_len(ncol(cazy)), function(j) spatial_p(rho_partial[, j], res_cazy[, j], res_taxa, FALSE))
dimnames(p_raw) <- dimnames(p_partial) <- dimnames(rho_raw)
q_raw     <- matrix(p.adjust(p_raw,     method = "BH"), nrow(p_raw),     dimnames = dimnames(p_raw))
q_partial <- matrix(p.adjust(p_partial, method = "BH"), nrow(p_partial), dimnames = dimnames(p_partial))

long_out <- function(rho, p, q, type) {
  data.frame(OTU_ID = rep(rownames(rho), ncol(rho)),
             taxon  = rep(taxa$display, ncol(rho)),
             trait  = rep(taxa$trait, ncol(rho)),
             cazy   = rep(gsub("\n", " ", colnames(rho)), each = nrow(rho)),
             type   = type, rho = as.vector(rho), p = as.vector(p), q = as.vector(q),
             stringsAsFactors = FALSE)
}
write.csv(rbind(long_out(rho_raw, p_raw, q_raw, "raw"),
                long_out(rho_partial, p_partial, q_partial, "partial (AM basal area)")),
          file.path(out_dir, "21d_negative_responders_cazy_correlations.csv"), row.names = FALSE)
cat(sprintf("Cells with spatial p < %.2f: raw %d, partial %d; BH q < %.2f: raw %d, partial %d (of %d)\n",
            ALPHA, sum(p_raw < ALPHA), sum(p_partial < ALPHA), ALPHA, sum(q_raw < ALPHA),
            sum(q_partial < ALPHA), length(p_raw)))
cat("CAZy vs AM basal area (Spearman rho):\n")
print(round(cor(r_env, r_cazy)[1, ], 2))

# ── Figure ────────────────────────────────────────────────────────────────────

n_tax  <- nrow(taxa)
n_cazy <- ncol(cazy)
sections <- vapply(RESPONSE_DEFS, `[[`, character(1), "section")
col_x  <- seq_len(n_cazy) + cumsum(c(0, diff(match(sections, unique(sections))) != 0)) * 0.4
row_y  <- rev(seq_len(n_tax))
xlim   <- c(0.5, max(col_x) + 0.5)
ylim   <- c(0.5, n_tax + 0.5)
trait_runs <- rle(taxa$trait)
run_end    <- cumsum(trait_runs$lengths)
run_start  <- run_end - trait_runs$lengths + 1
separators <- n_tax - run_end[-length(run_end)] + 0.5

draw_heatmap <- function(rho, p, q, title) {
  plot.new()
  plot.window(xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i")
  for (j in seq_len(n_cazy)) {
    cols <- HEAT_COLORS[round((rho[, j] + 1) * 100) + 1]
    rect(col_x[j] - 0.48, row_y - 0.48, col_x[j] + 0.48, row_y + 0.48, col = cols, border = NA)
    txt <- paste0(sprintf("%.2f", rho[, j]), ifelse(q[, j] < ALPHA, "*", ""))
    text(col_x[j], row_y, txt, cex = 0.62, font = ifelse(p[, j] < ALPHA, 2, 1),
         col = ifelse(abs(rho[, j]) > 0.6, "white", "gray15"))
  }
  segments(xlim[1], separators, xlim[2], separators, lty = 2, col = "gray40", lwd = 0.9)
  text(col_x, ylim[1] - 0.3, colnames(rho), srt = 50, adj = c(1, 1), xpd = NA, cex = 0.72)
  for (s in unique(sections)) {
    xs <- col_x[sections == s]
    segments(min(xs) - 0.45, ylim[2] + 0.35, max(xs) + 0.45, ylim[2] + 0.35, xpd = NA, col = "gray30")
    text(mean(xs), ylim[2] + 0.75, s, xpd = NA, cex = 0.72, col = "gray20")
  }
  mtext(title, side = 3, line = 1.6, cex = 0.85, font = 2)
}

open_png(file.path(out_dir, "21d_negative_responders_cazy_heatmap.png"),
         width_px = 2100, height_px = 420 + 34 * n_tax)
layout(matrix(c(1, 2, 3, 4, 5, 5, 5, 5), nrow = 2, byrow = TRUE),
       widths = c(3.2, 4.6, 4.6, 1.8), heights = c(n_tax + 4, 3.2))
par(oma = c(0, 0.5, 2.2, 0.5), las = 1)
row_cex <- 0.8

# Taxon labels
par(mar = c(7, 0, 3.5, 0.3))
plot.new()
plot.window(xlim = c(0, 1), ylim = ylim, yaxs = "i")
otu_w <- strwidth(paste0("  ", taxa$OTU_ID), cex = row_cex * 0.85)
text(1, row_y, taxa$OTU_ID, adj = c(1, 0.5), cex = row_cex * 0.85, col = "gray50")
text(1 - otu_w, row_y, taxa$display, adj = c(1, 0.5), cex = row_cex, font = ifelse(taxa$italic, 3, 1))
segments(0, separators, 1, separators, lty = 2, col = "gray40", lwd = 0.9)

par(mar = c(7, 0.4, 3.5, 0.4))
draw_heatmap(rho_raw, p_raw, q_raw, expression(bold("Spearman " * rho)))
draw_heatmap(rho_partial, p_partial, q_partial, expression(bold("Partial " * rho * ", controlling for AM basal area")))

# Trait group labels
par(mar = c(7, 0.6, 3.5, 0))
plot.new()
plot.window(xlim = c(0, 1), ylim = ylim, yaxs = "i")
segments(0, separators, 1, separators, lty = 2, col = "gray40", lwd = 0.9)
text(0.04, n_tax + 1 - (run_start + run_end) / 2, trait_runs$values, adj = c(0, 0.5), cex = row_cex, col = "gray15")
mtext("Trait group", side = 3, line = 0.6, cex = 0.72, font = 2)

# Legend: color scale and significance marks
par(mar = c(0.5, 1, 0, 1))
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))
bx <- seq(0.30, 0.55, length.out = length(HEAT_COLORS) + 1)
rect(bx[-length(bx)], 0.55, bx[-1], 0.75, col = HEAT_COLORS, border = NA)
rect(0.30, 0.55, 0.55, 0.75, border = "gray60")
text(c(0.30, 0.425, 0.55), 0.47, c("−1", "0", "1"), cex = 0.75, adj = c(0.5, 1))
text(0.425, 0.9, expression(bold("Spearman " * rho)), cex = 0.8)
text(0.60, 0.72, "Bold: spatial-null p < 0.05", adj = c(0, 0.5), cex = 0.75, font = 2)
text(0.60, 0.52, "*: BH q < 0.05 across the heatmap", adj = c(0, 0.5), cex = 0.75)

mtext(sprintf("Negative responders to AM basal area (TITAN, ITS; n = %d) vs. CAZyme categories", n_tax),
      outer = TRUE, side = 3, line = 0.6, font = 2, cex = 0.95)
dev.off()
cat("Figure saved to", file.path(out_dir, "21d_negative_responders_cazy_heatmap.png"), "\n")
