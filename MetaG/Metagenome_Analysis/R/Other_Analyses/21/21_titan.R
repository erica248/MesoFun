# Figure 21: Which fungal taxa change along a tree gradient? (TITAN)
# Main gradient: AM basal area, the tree predictor in the Table 17 CAZy models. A spatial-null
# screen of six AM/EM stem and basal-area gradients also favored it (community p = 0.007).
# Follows the TITAN approach of Kennedy & Thompson (03_soils_analyses.R, block 9), with additions
# for this smaller, spatially clustered design.
#
# Input: ITS and 18S AMF OTU tables as relative abundance (proportion of each stake's reads).
#   Not CLR: IndVal needs non-negative abundances and true zeros (its frequency term counts
#   presences), and both are lost under CLR. IndVal is unaffected by rescaling a taxon, so only the
#   per-stake normalization matters. OTUs found in fewer than MIN_OCC stakes are dropped.
#   Stakes with fewer than MIN_DEPTH reads are dropped from both datasets (no ITS stake is near it):
#   at low depth, absences are mostly undetected taxa, which IndVal would read as true absences.
#   AMF is also run with every stake as a sensitivity check.
#
# A taxon counts as an indicator when (as in the reference) purity >= 0.95, reliability >= 0.95,
# and BH-adjusted TITAN p <= 0.05. It is also "robust to spatial structure" when its best split
# beats a spatially constrained null (BH q <= 0.05). The tree gradients are spatially clustered, and
# TITAN's free permutations assume exchangeable stakes, which inflates significance. The null
# keeps each taxon fixed and replaces the gradient with Moran spectral randomizations of it (same
# spatial autocorrelation, no link to the taxa; utils_spatial.R). Its statistic is the maximum
# IndVal across all candidate splits, so it also accounts for TITAN choosing the best split.
# A community-level version compares the number of taxa with spatial p <= 0.05 with its null.
#
# Direction: TITAN2 codes maxgrp/filter 1 as decreasers (Z-) and 2 as increasers (Z+). The
# reference script labels 1 as Z+, which reverses its directions.
#
# Set TITAN_GRADIENT to run another gradient (see GRADIENTS). Results are cached in
# data/titan_<gradient>.rds and reused until the inputs or settings change.
# A fresh run takes about 30 minutes (TITAN runs on one core, because its parallel bootstrap
# ignores the seed). Set TITAN_QUICK=1 for a fast exploratory run with fewer replicates.
# Outputs to figures/Other_Analyses/21/<gradient>/

suppressMessages({
  library(dplyr)
  library(TITAN2)
})
source("R/00_config.R")
source("R/utils_base_plots.R")
source("R/utils_spatial.R")

GRADIENTS <- list(
  am_basal_area = list(column = "AM_basal_area_cm2_per_m2", name = "AM basal area",
                       label = expression("AM basal area (cm"^2*" m"^-2*")")),
  am_stems      = list(column = "AM_stems_per_m2", name = "AM stem density",
                       label = expression("AM stem density (stems m"^-2*")"))
)
GRADIENT_KEY  <- Sys.getenv("TITAN_GRADIENT", "am_basal_area")
if (!GRADIENT_KEY %in% names(GRADIENTS)) stop("TITAN_GRADIENT must be one of: ", paste(names(GRADIENTS), collapse = ", "))
GRADIENT      <- GRADIENTS[[GRADIENT_KEY]]$column
GRADIENT_NAME <- GRADIENTS[[GRADIENT_KEY]]$name
GRADIENT_LAB  <- GRADIENTS[[GRADIENT_KEY]]$label
MIN_OCC       <- 5
MIN_DEPTH     <- 1000
MIN_SPLT      <- 5
PUR_CUT       <- 0.95
REL_CUT       <- 0.95
ALPHA         <- 0.05
QUICK         <- Sys.getenv("TITAN_QUICK") == "1"
NUM_PERM      <- if (QUICK) 99  else 999
N_BOOT        <- if (QUICK) 50  else 500
N_SPATIAL     <- if (QUICK) 999 else 9999
SEED          <- 2026
CORES         <- max(1, parallel::detectCores() - 1)
CORRELATES    <- c(GRADIENT, setdiff(c("AM_basal_area_cm2_per_m2", "AM_stems_per_m2", "EM_stems_per_m2",
                                     "pH", "CN_ratio", "VWC"), GRADIENT))
RANKS         <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
MIN_BOOTSTRAP <- 80

PATH_AMF <- file.path(PROJECT_ROOT, "data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_clean_no_dada_bootstrap_filtering.csv")

cache_path <- file.path(DATA_DIR, sprintf("titan_%s%s.rds", GRADIENT_KEY, if (QUICK) "_quick" else ""))
out_dir    <- file.path(FIG_DIR, "21", GRADIENT_KEY)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stake_data <- read_stake_data()
its_long   <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
amf_long   <- read.csv(PATH_AMF,       check.names = FALSE)

# ── Data ──────────────────────────────────────────────────────────────────────

build_dataset <- function(long, name, min_depth) {
  long   <- long[long$stake %in% stake_data$stake, ]
  counts <- tapply(long$read_count, list(long$stake, long$OTU_ID), sum)
  counts[is.na(counts)] <- 0
  depth  <- rowSums(counts)
  stakes <- names(depth)[depth >= min_depth]
  rel    <- counts[stakes, , drop = FALSE] / depth[stakes]
  rel    <- rel[, colSums(rel > 0) >= MIN_OCC, drop = FALSE]
  sd     <- stake_data[match(stakes, stake_data$stake), ]
  list(name = name, rel = rel, env = sd[[GRADIENT]], x = sd$x, y = sd$y,
       stand_type = sd$stand_type, stakes = stakes,
       dropped = setdiff(names(depth), stakes), n_otus_total = ncol(counts))
}

datasets <- list(
  build_dataset(its_long, "ITS",            MIN_DEPTH),
  build_dataset(amf_long, "AMF",            MIN_DEPTH),
  build_dataset(amf_long, "AMF_all_stakes", 0)
)
names(datasets) <- vapply(datasets, `[[`, character(1), "name")

for (ds in datasets) {
  cat(sprintf("%-15s %2d stakes x %3d OTUs (of %d; occurrence >= %d)%s\n", ds$name,
              nrow(ds$rel), ncol(ds$rel), ds$n_otus_total, MIN_OCC,
              if (length(ds$dropped)) paste0("; dropped for depth: ", paste(ds$dropped, collapse = ", ")) else ""))
}

# Lowest rank assigned with bootstrap >= MIN_BOOTSTRAP; species names carry their genus.
taxon_labels <- function(tax) {
  vapply(seq_len(nrow(tax)), function(i) {
    ok <- vapply(RANKS, function(r) {
      !is.na(tax[[r]][i]) && tax[[r]][i] != "" &&
        !is.na(tax[[paste0(r, "_bootstrap")]][i]) && tax[[paste0(r, "_bootstrap")]][i] >= MIN_BOOTSTRAP
    }, logical(1))
    if (!any(ok)) return("Unassigned")
    rank <- RANKS[max(which(ok))]
    if (rank == "Species") paste(tax$Genus[i], tax$Species[i])
    else if (rank == "Genus") paste(tax$Genus[i], "sp.")
    else paste0(tax[[rank]][i], " (", tolower(rank), ")")
  }, character(1))
}

taxonomy_table <- function(long) {
  cols <- intersect(c("OTU_ID", RANKS, paste0(RANKS, "_bootstrap"), "primary_lifestyle", "guild"), names(long))
  tax  <- long[!duplicated(long$OTU_ID), cols]
  tax$label <- taxon_labels(tax)
  tax[, intersect(c("OTU_ID", "label", RANKS, "primary_lifestyle", "guild"), names(tax))]
}
taxonomy <- list(ITS = taxonomy_table(its_long), AMF = taxonomy_table(amf_long))

# ── Spatially constrained null ────────────────────────────────────────────────

# TITAN's candidate splits: split k puts the MIN_SPLT + k - 1 lowest stakes in group 1.
titan_partitions <- function(env) {
  r <- rank(env, ties.method = "first")
  sapply(seq_len(length(env) - 2 * MIN_SPLT + 1), function(k) r > MIN_SPLT + k - 1)
}

# IndVal as TITAN computes it (ivTot = FALSE): relative mean abundance x frequency, larger group.
max_indval <- function(env, rel) {
  parts <- titan_partitions(env)
  iv <- vapply(seq_len(ncol(parts)), function(k) {
    hi <- parts[, k]
    m1 <- colMeans(rel[!hi, , drop = FALSE]); m2 <- colMeans(rel[hi, , drop = FALSE])
    f1 <- colMeans(rel[!hi, , drop = FALSE] > 0); f2 <- colMeans(rel[hi, , drop = FALSE] > 0)
    100 * pmax(m1 / (m1 + m2) * f1, m2 / (m1 + m2) * f2)
  }, numeric(ncol(rel)))
  apply(iv, 1, max)
}

spatial_test <- function(ds) {
  eigenvectors <- spatial_eigenvectors(ds$x, ds$y)
  set.seed(SEED)
  null_env <- replicate(N_SPATIAL, spatial_randomize(ds$env, eigenvectors))
  obs  <- max_indval(ds$env, ds$rel)
  null <- do.call(rbind, par_tasks(N_SPATIAL, function(j) max_indval(null_env[, j], ds$rel), CORES))
  p    <- (1 + colSums(sweep(null, 2, obs, ">="))) / (1 + N_SPATIAL)

  # Each null replicate judged against the others, for the null count of taxa with p <= ALPHA.
  null_p <- apply(null, 2, function(v) (N_SPATIAL - rank(v, ties.method = "min") + 1) / N_SPATIAL)
  n_null <- rowSums(null_p <= ALPHA)
  n_obs  <- sum(p <= ALPHA)
  list(p = p, n_obs = n_obs, n_null_mean = mean(n_null), n_null_q95 = unname(quantile(n_null, 0.95)),
       p_community = (1 + sum(n_null >= n_obs)) / (1 + N_SPATIAL))
}

# ── Models (cached) ───────────────────────────────────────────────────────────

settings <- list(GRADIENT, MIN_OCC, MIN_DEPTH, MIN_SPLT, PUR_CUT, REL_CUT, NUM_PERM, N_BOOT, N_SPATIAL,
                 SEED, lapply(datasets, function(ds) list(ds$rel, ds$env, ds$x, ds$y)))
# Rounded text, so the key matches across machines and R versions.
settings <- rapply(settings, function(v) if (is.double(v)) round(v, 6) else v, how = "replace")
key_file <- tempfile()
writeLines(deparse(settings), key_file)
cache_key <- unname(tools::md5sum(key_file))
unlink(key_file)

cached <- if (file.exists(cache_path)) readRDS(cache_path) else NULL

if (!is.null(cached) && identical(cached$key, cache_key)) {
  cat("Using cached results from", cache_path, "\n")
  fits    <- cached$fits
  spatial <- cached$spatial
} else {
  fits <- lapply(datasets, function(ds) {
    cat("Running TITAN:", ds$name, "\n")
    set.seed(SEED)
    fit <- NULL
    invisible(capture.output(suppressMessages(suppressWarnings(
      fit <- titan(ds$env, ds$rel, minSplt = MIN_SPLT, numPerm = NUM_PERM, boot = TRUE,
                   nBoot = N_BOOT, pur.cut = PUR_CUT, rel.cut = REL_CUT, ncpus = 1, messaging = FALSE)
    ))))
    fit
  })
  spatial <- lapply(datasets, function(ds) {
    cat("Spatial null:", ds$name, "\n")
    spatial_test(ds)
  })
  saveRDS(list(key = cache_key, fits = fits, spatial = spatial), cache_path)
}

# ── Results tables ────────────────────────────────────────────────────────────

taxa_table <- function(ds) {
  sm  <- as.data.frame(fits[[ds$name]]$sppmax)
  tax <- taxonomy[[if (ds$name == "ITS") "ITS" else "AMF"]]
  sp  <- spatial[[ds$name]]
  out <- data.frame(
    dataset         = ds$name,
    OTU_ID          = rownames(sm),
    n_stakes        = sm$freq,
    mean_rel_abund_pct = 100 * colMeans(ds$rel)[rownames(sm)],
    direction       = c(NA, "Z- (decreaser)", "Z+ (increaser)")[sm$maxgrp + 1],
    change_point    = sm$zenv.cp,
    cp_q05          = sm$`5%`,
    cp_q50          = sm$`50%`,
    cp_q95          = sm$`95%`,
    IndVal          = sm$IndVal,
    z_score         = sm$zscore,
    purity          = sm$purity,
    reliability     = sm$reliability,
    p_titan         = sm$obsiv.prob,
    q_titan         = p.adjust(sm$obsiv.prob, method = "BH"),
    p_spatial       = sp$p[rownames(sm)],
    q_spatial       = p.adjust(sp$p[rownames(sm)], method = "BH"),
    stringsAsFactors = FALSE, row.names = NULL
  )
  out$titan_indicator <- out$purity >= PUR_CUT & out$reliability >= REL_CUT & out$q_titan <= ALPHA
  out$spatially_robust <- out$titan_indicator & out$q_spatial <= ALPHA
  out <- left_join(out, tax, by = "OTU_ID")
  out[order(!out$titan_indicator, out$direction, out$change_point), ]
}

taxa_tables <- lapply(datasets, taxa_table)

for (n in names(taxa_tables)) {
  write.csv(taxa_tables[[n]], file.path(out_dir, sprintf("21_titan_%s_all_taxa.csv", n)), row.names = FALSE)
}

# Spearman correlations of indicator taxa with stake variables (BH across all tests in a dataset).
correlate_indicators <- function(ds, tab) {
  ind <- tab$OTU_ID[tab$titan_indicator]
  if (length(ind) == 0) return(NULL)
  vars <- stake_data[match(ds$stakes, stake_data$stake), CORRELATES]
  res <- do.call(rbind, lapply(ind, function(otu) {
    do.call(rbind, lapply(CORRELATES, function(v) {
      ct <- suppressWarnings(cor.test(ds$rel[, otu], vars[[v]], method = "spearman", exact = FALSE))
      data.frame(dataset = ds$name, OTU_ID = otu, variable = v, rho = unname(ct$estimate),
                 p = ct$p.value, stringsAsFactors = FALSE)
    }))
  }))
  res$q <- p.adjust(res$p, method = "BH")
  res
}

correlations <- do.call(rbind, Map(correlate_indicators, datasets, taxa_tables))
if (!is.null(correlations)) {
  write.csv(correlations, file.path(out_dir, "21_titan_correlations.csv"), row.names = FALSE)
  best <- correlations %>%
    group_by(dataset, OTU_ID) %>%
    slice_min(p, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(dataset, OTU_ID, best_variable = variable, best_rho = rho, best_q = q)
} else {
  best <- data.frame(dataset = character(), OTU_ID = character(), best_variable = character(),
                     best_rho = numeric(), best_q = numeric())
}

# bind_rows: only ITS has guild columns.
indicators <- bind_rows(lapply(taxa_tables, function(t) t[t$titan_indicator, ])) %>%
  left_join(best, by = c("dataset", "OTU_ID"))
write.csv(indicators, file.path(out_dir, "21_titan_indicator_taxa.csv"), row.names = FALSE)

summary_df <- do.call(rbind, lapply(datasets, function(ds) {
  tab <- taxa_tables[[ds$name]]
  sp  <- spatial[[ds$name]]
  sz  <- fits[[ds$name]]$sumz.cp
  w   <- 1 / as.matrix(dist(cbind(ds$x, ds$y)))
  diag(w) <- 0
  mi  <- ape::Moran.I(ds$env, w)
  data.frame(
    dataset = ds$name, n_stakes = nrow(ds$rel), n_otus_total = ds$n_otus_total,
    n_tested = nrow(tab),
    n_indicator = sum(tab$titan_indicator),
    n_decreasers = sum(tab$titan_indicator & tab$direction == "Z- (decreaser)"),
    n_increasers = sum(tab$titan_indicator & tab$direction == "Z+ (increaser)"),
    pct_indicator = 100 * mean(tab$titan_indicator),
    n_spatially_robust = sum(tab$spatially_robust),
    n_spatial_p05 = sp$n_obs, n_spatial_p05_null_mean = sp$n_null_mean,
    n_spatial_p05_null_q95 = sp$n_null_q95, p_community_spatial = sp$p_community,
    sumz_minus_cp = sz["fsumz-", "cp"], sumz_minus_q05 = sz["fsumz-", "0.05"], sumz_minus_q95 = sz["fsumz-", "0.95"],
    sumz_plus_cp  = sz["fsumz+", "cp"], sumz_plus_q05  = sz["fsumz+", "0.05"], sumz_plus_q95  = sz["fsumz+", "0.95"],
    gradient_moran_I = mi$observed, gradient_moran_p = mi$p.value,
    num_perm = NUM_PERM, n_boot = N_BOOT, n_spatial = N_SPATIAL,
    dropped_stakes = paste(ds$dropped, collapse = " "),
    stringsAsFactors = FALSE, row.names = NULL
  )
}))
write.csv(summary_df, file.path(out_dir, "21_titan_summary.csv"), row.names = FALSE)
print(summary_df[, 1:13], row.names = FALSE)

# ── Figures ───────────────────────────────────────────────────────────────────

DIR_COLORS <- c("Z- (decreaser)" = "#1a5276", "Z+ (increaser)" = "#7b241c")

# Change point and 5-95% bootstrap interval for each indicator; filled = spatially robust.
plot_indicators <- function(tab, ds_name) {
  ind <- tab[tab$titan_indicator, ]
  if (nrow(ind) == 0) {
    cat("No indicator taxa for", ds_name, "- skipping indicator plot\n")
    return(invisible(NULL))
  }
  ind <- ind[order(ind$direction, ind$change_point), ]
  labels <- paste0(ind$label, " (", ind$OTU_ID, ")")
  n  <- nrow(ind)
  yy <- rev(seq_len(n))
  cols <- DIR_COLORS[ind$direction]

  open_png(file.path(out_dir, sprintf("21_titan_indicators_%s.png", ds_name)),
           width_px = 1200, height_px = 260 + 26 * n)
  minimal_par(mar = c(4.5, max(nchar(labels)) * 0.42 + 1, 2.5, 1), oma = c(2, 0, 0, 0))
  plot(NA, xlim = range(c(0, ind$cp_q05, ind$cp_q95, tab$change_point), na.rm = TRUE), ylim = c(0.5, n + 0.5),
       yaxt = "n", xlab = GRADIENT_LAB, ylab = "",
       main = sprintf("%s indicator taxa along the %s gradient", sub("_", " ", ds_name), GRADIENT_NAME))
  axis(2, at = yy, labels = labels, cex.axis = 0.75, tick = FALSE)
  segments(ind$cp_q05, yy, ind$cp_q95, yy, col = cols, lwd = 1.5)
  points(ind$change_point, yy, pch = 21, cex = 1.3, col = cols,
         bg = ifelse(ind$spatially_robust, cols, "white"))
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, pt.cex = 1.2,
         pch = 21, col = c(DIR_COLORS, "gray30", "gray30"),
         pt.bg = c(DIR_COLORS, "gray30", "white"),
         legend = c("Decreaser (Z-)", "Increaser (Z+)", "Robust to spatial null", "TITAN only"))
  dev.off()
}

# Filtered sum(z) across candidate splits: community-level response to the gradient.
plot_sumz <- function(fit, ds_name) {
  ivz <- fit$ivz.f
  if (is.null(ivz) || all(ivz == 0, na.rm = TRUE)) return(invisible(NULL))
  open_png(file.path(out_dir, sprintf("21_titan_sumz_%s.png", ds_name)), width_px = 900, height_px = 650)
  minimal_par(mar = c(4.5, 4.5, 2.5, 1))
  plot(NA, xlim = range(fit$env), ylim = c(0, max(ivz, na.rm = TRUE)),
       xlab = GRADIENT_LAB, ylab = "Sum(z), pure and reliable taxa",
       main = sprintf("%s community change points", sub("_", " ", ds_name)))
  lines(fit$envcls, ivz[, 1], col = DIR_COLORS[1], lwd = 2)
  lines(fit$envcls, ivz[, 2], col = DIR_COLORS[2], lwd = 2)
  rug(fit$env, col = "gray40")
  legend("topright", bty = "n", lwd = 2, col = DIR_COLORS, legend = c("Decreasers (Z-)", "Increasers (Z+)"))
  dev.off()
}

# Relative abundance of spatially robust taxa against the gradient, colored by stand type.
plot_robust_taxa <- function(ds, tab, max_taxa = 12) {
  rob <- tab[tab$spatially_robust, ]
  if (nrow(rob) == 0) {
    cat("No spatially robust taxa for", ds$name, "- skipping abundance plot\n")
    return(invisible(NULL))
  }
  rob   <- head(rob[order(rob$p_spatial, -abs(rob$z_score)), ], max_taxa)
  n_col <- min(4, nrow(rob))
  n_row <- ceiling(nrow(rob) / n_col)
  open_png(file.path(out_dir, sprintf("21_titan_robust_taxa_%s.png", ds$name)),
           width_px = 330 * n_col, height_px = 310 * n_row + 60)
  minimal_par(mfrow = c(n_row, n_col), oma = c(3, 0, 0, 0), mar = c(4, 4.5, 2.5, 1))
  for (i in seq_len(nrow(rob))) {
    plot(ds$env, 100 * ds$rel[, rob$OTU_ID[i]], pch = 16, col = STAND_COLORS[ds$stand_type],
         xlab = GRADIENT_LAB, ylab = "Relative abundance (%)", cex.main = 0.85,
         main = paste0(rob$label[i], "\n", rob$OTU_ID[i], ", ", sub(" .*", "", rob$direction[i])))
    abline(v = rob$change_point[i], lty = 2, col = DIR_COLORS[rob$direction[i]])
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, pch = 16, col = STAND_COLORS[STAND_ORDER],
         legend = STAND_LABELS[STAND_ORDER])
  dev.off()
}

for (ds in datasets) {
  plot_indicators(taxa_tables[[ds$name]], ds$name)
  plot_sumz(fits[[ds$name]], ds$name)
  plot_robust_taxa(ds, taxa_tables[[ds$name]])
}
cat("Outputs saved to", out_dir, "\n")
