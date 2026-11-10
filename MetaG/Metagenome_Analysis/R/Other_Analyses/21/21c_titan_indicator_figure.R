# Figure 21c: TITAN indicator taxa (ITS and 18S AMF) along the AM basal area gradient.
# Indicators from script 21 (purity >= 0.95, reliability >= 0.95, BH TITAN p <= 0.05); AMF uses
# the depth-filtered stakes. Each row shows the distribution of the taxon's change point across
# TITAN's bootstrap replicates (those agreeing with its observed direction). Rows are grouped into
# negative and positive responders, then into trait groups (FungalTraits primary lifestyle for
# ITS; 18S AMF taxa are arbuscular mycorrhizal), sorted by change point within each group.
# Phylum and order shown only when assigned with bootstrap >= MIN_BOOTSTRAP.
#
# Also writes each ITS indicator's Spearman rho with Total CAZy genes per genome (fungal reads),
# raw and partial on AM basal area (residuals of ranks), since the taxa were selected for tracking
# AM basal area, which also predicts CAZymes. p-values use the spatially constrained null (Moran
# spectral randomization of CAZy, or of its residuals for partial rho), BH across taxa.
# Requires script 21 (TITAN_GRADIENT=am_basal_area) to have run. Outputs to figures/Other_Analyses/21/am_basal_area/

suppressMessages(library(dplyr))
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_spatial.R")

GRADIENT      <- "AM_basal_area_cm2_per_m2"
MIN_BOOTSTRAP <- 80
N_SPATIAL     <- 9999
SEED          <- 2026

PATH_AMF   <- file.path(PROJECT_ROOT, "data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_clean_no_dada_bootstrap_filtering.csv")
out_dir    <- file.path(FIG_DIR, "21", "am_basal_area")
cache_path <- file.path(DATA_DIR, "titan_am_basal_area.rds")
if (!file.exists(cache_path)) stop("Run 21_titan.R with TITAN_GRADIENT=am_basal_area first.")
fits <- readRDS(cache_path)$fits

DIR_COLORS <- c("Z- (decreaser)" = "#0571b0", "Z+ (increaser)" = "#ca0020")
DIR_TITLES <- c("Z- (decreaser)" = "Negative responders (Z−)", "Z+ (increaser)" = "Positive responders (Z+)")
PHYLUM_COLORS <- c(
  Ascomycota        = "#88ccee",
  Basidiomycota     = "#cc6677",
  Mortierellomycota = "#ddcc77",
  Mucoromycota      = "#117733",
  Chytridiomycota   = "#882255",
  Zoopagomycota     = "#44aa99",
  Rozellomycota     = "#999933",
  Aphelidiomycota   = "#aa4499",
  Unassigned        = "gray85"
)
TRAIT_ORDER <- c("Litter saprotroph", "Wood saprotroph", "Soil saprotroph", "Unspecified saprotroph",
                 "Ectomycorrhizal", "Arbuscular mycorrhizal", "Plant pathogen", "Animal parasite",
                 "Mycoparasite", "Other", "Unknown")

# ── Indicators from both datasets ─────────────────────────────────────────────

assigned <- function(name, boot) !is.na(name) & name != "" & !is.na(boot) & boot >= MIN_BOOTSTRAP

load_indicators <- function(dataset, long) {
  tab <- read.csv(file.path(out_dir, sprintf("21_titan_%s_all_taxa.csv", dataset)))
  tab <- tab[tab$titan_indicator, ]
  cols <- intersect(c("OTU_ID", "Phylum", "Phylum_bootstrap", "Order", "Order_bootstrap", "primary_lifestyle"), names(long))
  tax <- long[!duplicated(long$OTU_ID), cols]
  tax <- tax[match(tab$OTU_ID, tax$OTU_ID), ]
  fit <- fits[[dataset]]
  idx <- match(tab$OTU_ID, rownames(fit$sppmax))
  data.frame(
    dataset   = dataset,
    OTU_ID    = tab$OTU_ID,
    label     = tab$label,
    direction = tab$direction,
    change_point = tab$change_point,
    phylum    = ifelse(assigned(tax$Phylum, tax$Phylum_bootstrap), tax$Phylum, "Unassigned"),
    order     = ifelse(assigned(tax$Order, tax$Order_bootstrap),
                       sub("_ord_Incertae_sedis", " incertae sedis", tax$Order), "Unassigned"),
    lifestyle = if ("primary_lifestyle" %in% names(tax)) tax$primary_lifestyle else NA,
    fit_row   = idx,
    stringsAsFactors = FALSE
  )
}

its_long <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
amf_long <- read.csv(PATH_AMF,       check.names = FALSE)
ind <- rbind(load_indicators("ITS", its_long), load_indicators("AMF", amf_long))
ind$phylum[!ind$phylum %in% names(PHYLUM_COLORS)] <- "Unassigned"

pretty_guild <- function(lifestyle) {
  g <- ifelse(is.na(lifestyle) | lifestyle == "", "Unknown",
              paste0(toupper(substr(lifestyle, 1, 1)), gsub("_", " ", substring(lifestyle, 2))))
  ifelse(g %in% TRAIT_ORDER, g, "Other")
}
ind$trait <- ifelse(ind$dataset == "AMF", "Arbuscular mycorrhizal", pretty_guild(ind$lifestyle))

# Names below genus level in italics; higher-rank and incertae sedis labels in plain text.
ind$display <- ifelse(grepl("_gen_Incertae_sedis", ind$label),
                      paste(sub("_gen_Incertae_sedis.*", "", ind$label), "(incertae sedis)"), ind$label)
ind$italic  <- !grepl("\\(", ind$display) & ind$display != "Unassigned"

# Bootstrap change points that agree with the observed direction.
ind$boot_cps <- lapply(seq_len(nrow(ind)), function(i) {
  ma  <- fits[[ind$dataset[i]]]$metricArray
  grp <- if (ind$direction[i] == "Z- (decreaser)") 1 else 2
  cps <- ma[ind$fit_row[i], 2, ]
  cps[!is.na(cps) & ma[ind$fit_row[i], 1, ] == grp]
})

# ── Row layout: direction block > trait group > change point ──────────────────

ind$dir_rank   <- match(ind$direction, names(DIR_COLORS))
ind$trait_rank <- match(ind$trait, TRAIT_ORDER)
ind <- ind[order(ind$dir_rank, ind$trait_rank, ind$change_point), ]

slot <- integer(nrow(ind))
header_slot <- integer(0)
s <- 0
for (d in unique(ind$dir_rank)) {
  s <- s + 1
  header_slot <- c(header_slot, s)
  rows <- which(ind$dir_rank == d)
  slot[rows] <- s + seq_along(rows)
  s <- s + length(rows)
}
n_slots  <- s
ind$y    <- n_slots + 1 - slot
header_y <- n_slots + 1 - header_slot
ylim     <- c(0.4, n_slots + 0.6)

# Trait groups within each direction block, for dashed separators and labels.
groups <- ind %>%
  group_by(direction, trait) %>%
  summarise(top = max(y), bottom = min(y), .groups = "drop") %>%
  arrange(desc(top))
blocks <- ind %>%
  group_by(direction) %>%
  summarise(top = max(y), bottom = min(y), .groups = "drop")
separators <- groups$bottom[groups$bottom > min(groups$bottom)] - 0.5
separators <- setdiff(separators, blocks$bottom - 0.5)

stake_data <- read_stake_data()
env_all    <- stake_data[[GRADIENT]]

# ── Figure ────────────────────────────────────────────────────────────────────

panel_frame <- function(xlim) {
  plot.new()
  plot.window(xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i")
}
header <- function(txt) mtext(txt, side = 3, line = 0.4, cex = 0.75, font = 2)
draw_separators <- function(xlim) {
  segments(xlim[1], separators, xlim[2], separators, lty = 2, col = "gray55", lwd = 0.8)
}

open_png(file.path(out_dir, "21c_titan_indicator_taxa.png"),
         width_px = 2000, height_px = 330 + 28 * n_slots)
layout(matrix(c(1:6, rep(7, 6)), nrow = 2, byrow = TRUE),
       widths = c(3.4, 0.8, 0.55, 2.0, 5.5, 1.9), heights = c(n_slots + 1, 6))
par(oma = c(0, 0.5, 2, 0.5), las = 1)
row_cex <- 0.78

# 1. Taxon (and OTU ID), with direction block headers
par(mar = c(4.5, 0, 1.5, 0.3))
panel_frame(c(0, 1))
draw_separators(c(0, 1))
otu_w <- strwidth(paste0("  ", ind$OTU_ID), cex = row_cex * 0.85)
text(1, ind$y, ind$OTU_ID, adj = c(1, 0.5), cex = row_cex * 0.85, col = "gray50")
text(1 - otu_w, ind$y, ind$display, adj = c(1, 0.5), cex = row_cex, font = ifelse(ind$italic, 3, 1))
n_dir <- table(factor(ind$direction, levels = names(DIR_COLORS)))
dirs_present <- names(DIR_COLORS)[n_dir > 0]
text(0.02, header_y, sprintf("%s, n = %d", DIR_TITLES[dirs_present], n_dir[dirs_present]),
     adj = c(0, 0.5), font = 2, cex = 0.88, col = DIR_COLORS[dirs_present])
header("Taxon")

# 2. Data source
panel_frame(c(0, 1))
draw_separators(c(0, 1))
is_amf <- ind$dataset == "AMF"
rect(0.08, ind$y - 0.36, 0.92, ind$y + 0.36, col = ifelse(is_amf, "gray25", "gray88"), border = NA)
text(0.5, ind$y, ifelse(is_amf, "18S", "ITS"), cex = row_cex * 0.85, font = 2,
     col = ifelse(is_amf, "white", "gray20"))
header("Data")

# 3. Phylum
panel_frame(c(0, 1))
draw_separators(c(0, 1))
rect(0.15, ind$y - 0.42, 0.85, ind$y + 0.42, col = PHYLUM_COLORS[ind$phylum], border = "white")
header("Phylum")

# 4. Order
panel_frame(c(0, 1))
draw_separators(c(0, 1))
text(0.04, ind$y, ind$order, adj = c(0, 0.5), cex = row_cex, col = "gray20")
header("Order")

# 5. Change-point distributions across bootstrap replicates
xlim <- c(0, max(env_all) * 1.03)
panel_frame(xlim)
for (b in seq_len(nrow(blocks))) {
  rect(xlim[1], blocks$bottom[b] - 0.5, xlim[2], blocks$top[b] + 0.5,
       border = DIR_COLORS[blocks$direction[b]], lwd = 1.2)
}
draw_separators(xlim)
for (i in seq_len(nrow(ind))) {
  cps <- ind$boot_cps[[i]]
  col <- DIR_COLORS[ind$direction[i]]
  base <- ind$y[i] - 0.42
  segments(xlim[1], base, xlim[2], base, col = "gray88", lwd = 0.6)
  if (length(unique(cps)) < 2) {
    segments(cps[1], base, cps[1], base + 0.84, col = col, lwd = 2)
    next
  }
  dens <- density(cps, from = xlim[1], to = xlim[2], n = 256)
  h <- base + 0.84 * dens$y / max(dens$y)
  polygon(c(dens$x, rev(dens$x)), c(h, rep(base, length(h))),
          col = adjustcolor(col, alpha.f = 0.6), border = col, lwd = 0.8)
}
axis(1, cex.axis = 0.7, tcl = -0.25, mgp = c(2, 0.4, 0))
points(env_all, rep(ylim[1], length(env_all)), pch = "|", cex = 0.8,
       col = STAND_COLORS[stake_data$stand_type], xpd = NA)
mtext(expression("AM basal area (cm"^2*" m"^-2*")"), side = 1, line = 2.4, cex = 0.72)
header("Change point (bootstrap distribution)")

# 6. Trait group labels, centered on each sub-box
par(mar = c(4.5, 0.6, 1.5, 0))
panel_frame(c(0, 1))
draw_separators(c(0, 1))
text(0.03, (groups$top + groups$bottom) / 2, groups$trait, adj = c(0, 0.5), cex = row_cex, col = "gray15")
header("Trait group")

# 7. Legends
par(mar = c(0, 1, 0, 1))
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))
phyla <- names(PHYLUM_COLORS)[names(PHYLUM_COLORS) %in% ind$phylum]
legend(0.00, 0.95, legend = phyla, fill = PHYLUM_COLORS[phyla], border = "white", title = "Phylum",
       title.font = 2, title.adj = 0, bty = "n", cex = 0.72, ncol = 3, xjust = 0, yjust = 1)
legend(0.40, 0.95, legend = c("ITS (all fungi)", "18S (AM fungi)"), fill = c("gray88", "gray25"),
       border = "white", title = "Data", title.font = 2, title.adj = 0, bty = "n", cex = 0.72,
       xjust = 0, yjust = 1)
legend(0.57, 0.95, legend = c("Negative (decreases with AM basal area)", "Positive (increases with AM basal area)"),
       fill = adjustcolor(DIR_COLORS, alpha.f = 0.6), border = DIR_COLORS, title = "Response",
       title.font = 2, title.adj = 0, bty = "n", cex = 0.72, xjust = 0, yjust = 1)
legend(0.84, 0.95, legend = STAND_LABELS[STAND_ORDER], col = STAND_COLORS[STAND_ORDER], pch = "|",
       title = "Stakes (axis ticks)", title.font = 2, title.adj = 0, bty = "n", cex = 0.72,
       xjust = 0, yjust = 1)

mtext("Fungal indicator taxa along the AM basal area gradient (TITAN)", outer = TRUE, side = 3,
      line = 0.5, font = 2, cex = 0.95)
dev.off()
cat("Figure saved to", file.path(out_dir, "21c_titan_indicator_taxa.png"), "\n")

# ── ITS indicators: correlation with Total CAZy ───────────────────────────────

its_long <- its_long[its_long$stake %in% stake_data$stake, ]
counts <- tapply(its_long$read_count, list(its_long$stake, its_long$OTU_ID), sum)
counts[is.na(counts)] <- 0
its_ind <- ind[ind$dataset == "ITS", ]
rel <- (counts / rowSums(counts))[, its_ind$OTU_ID, drop = FALSE]
sd  <- stake_data[match(rownames(rel), stake_data$stake), ]

total_cazy <- read_total_cazy_pgc()
total_cazy$stake <- sub(".*?([0-9]{2}-[0-9]{2}).*", "\\1", total_cazy$sample)
total_cazy <- total_cazy %>% group_by(stake) %>% summarise(pgc = mean(pgc), .groups = "drop")
cazy <- total_cazy$pgc[match(rownames(rel), total_cazy$stake)]
stopifnot(all(is.finite(cazy)))

rank_cols <- function(m) apply(m, 2, rank)
two_sided_p <- function(obs, null) (1 + colSums(abs(null) >= rep(abs(obs), each = nrow(null)))) / (1 + nrow(null))

r_env    <- rank(sd[[GRADIENT]])
r_cazy   <- rank(cazy)
r_taxa   <- rank_cols(rel)
res_cazy <- residuals(lm(r_cazy ~ r_env))
res_taxa <- residuals(lm(r_taxa ~ r_env))

eigenvectors <- spatial_eigenvectors(sd$x, sd$y)
set.seed(SEED)
null_raw     <- cor(rank_cols(replicate(N_SPATIAL, spatial_randomize(cazy, eigenvectors))), r_taxa)
null_partial <- cor(replicate(N_SPATIAL, spatial_randomize(res_cazy, eigenvectors)), res_taxa)

its_ind$rho_cazy         <- cor(r_cazy, r_taxa)[1, ]
its_ind$p_rho_cazy       <- two_sided_p(its_ind$rho_cazy, null_raw)
its_ind$q_rho_cazy       <- p.adjust(its_ind$p_rho_cazy, method = "BH")
its_ind$partial_rho_cazy <- cor(res_cazy, res_taxa)[1, ]
its_ind$p_partial_cazy   <- two_sided_p(its_ind$partial_rho_cazy, null_partial)
its_ind$q_partial_cazy   <- p.adjust(its_ind$p_partial_cazy, method = "BH")

cat(sprintf("Total CAZy vs AM basal area: Spearman rho = %+.2f\n", cor(r_cazy, r_env)))
write.csv(its_ind[, c("OTU_ID", "display", "phylum", "order", "trait", "direction", "change_point",
                      "rho_cazy", "p_rho_cazy", "q_rho_cazy", "partial_rho_cazy", "p_partial_cazy", "q_partial_cazy")],
          file.path(out_dir, "21c_titan_taxa_cazy_correlations.csv"), row.names = FALSE)
