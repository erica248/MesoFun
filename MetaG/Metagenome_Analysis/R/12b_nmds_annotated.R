# Figure 3b: NMDS ordination identical to 12_nmds_ordination.R but restricted to
# CAZy families with known substrate annotations (same annotated-family set as Figure 11).
# Outputs to figures/12b/with_ash/ and figures/12b/without_ash/

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(vegan)
  library(multcompView)
})
source("R/00_config.R")
source("R/utils_base_plots.R")

cazy_mat_raw  <- read_cazy_matrix(PATH_CAZY_MATRIX)
lookup_raw    <- read_cazy_lookup()
stake_data    <- readRDS("/Users/peterfalb/Documents/Research/Kennedy/ForestGEO/MesoFun/data/stake_data.RData") %>% filter(metagenomics == "yes")
stake_data$AM_stems <- stake_data$AM_stems_per_m2
orthodb       <- read.delim(PATH_ORTHODB_GEQ, check.names = FALSE) %>% select(sample, orthodb_geo_mean)
cazy_long_v2_raw <- readRDS(PATH_CAZY_LONG_V2_RDS)
cov_cols      <- c("pH", "CN_ratio", "vwc_2026-06-15", "AM_stems", "total_basal_area_cm2_per_m2")

its_qpcr <- read.csv(PATH_ITS_QPCR, check.names = FALSE) %>%
  mutate(stake      = sprintf("%02d-%02d", Column, Row),
         its_copies = as.numeric(gsub("[, ]", "", ITS_Copies))) %>%
  select(stake, its_copies)

its_clean  <- read.csv(PATH_ITS_CLEAN, check.names = FALSE)
sap_pct_df <- its_clean %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = TRUE),
    sap_reads   = sum(read_count[grepl("saprotroph", primary_lifestyle,
                                        ignore.case = TRUE)], na.rm = TRUE),
    sap_pct     = sap_reads / total_reads,
    .groups     = "drop"
  ) %>%
  select(stake, sap_pct)

annotated_bases <- lookup_raw %>%
  transmute(family_base = str_remove(family, "_[0-9]+$"), origin = origin) %>%
  filter(!is.na(origin), origin != "Unknown") %>%
  distinct(family_base) %>%
  pull(family_base)

ash_subsets <- list(
  list(name = "with_ash",    stands = c("pine", "oak", "mixed", "ash")),
  list(name = "without_ash", stands = STAND_ORDER_V2)
)

for (sub_info in ash_subsets) {
  stand_order <- sub_info$stands
  out_dir     <- file.path(FIG_DIR, "12b", sub_info$name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cazy_long_v2 <- cazy_long_v2_raw %>%
    filter(stand_type %in% stand_order) %>%
    mutate(stand_type = factor(stand_type, levels = stand_order))

  sample_meta <- cazy_long_v2 %>% distinct(sample, stand_type) %>% arrange(stand_type, sample)
  keep_samps  <- sample_meta$sample

  total_hits_ordi <- rowSums(cazy_mat_raw[, keep_samps])
  ordi_fams       <- cazy_mat_raw$family[total_hits_ordi >= 20]
  ordi_fams       <- ordi_fams[str_remove(ordi_fams, "_[0-9]+$") %in% annotated_bases]
  cat("Families after >=20 hits + annotation filter (", sub_info$name, "):", length(ordi_fams), "\n")

  pgc_ordi_counts <- as.matrix(cazy_mat_raw[cazy_mat_raw$family %in% ordi_fams, keep_samps])

  geo_means <- orthodb$orthodb_geo_mean[match(keep_samps, orthodb$sample)]
  pgc_ordi  <- t(sweep(pgc_ordi_counts, 2, geo_means, FUN = "/"))
  rownames(pgc_ordi) <- keep_samps

  cat("NMDS: community matrix", nrow(pgc_ordi), "samples x", ncol(pgc_ordi), "families\n")
  set.seed(42)
  nmds_fit <- metaMDS(pgc_ordi, distance = "bray", k = 2, trymax = 100, trace = FALSE)
  cat("NMDS stress:", round(nmds_fit$stress, 4), "\n")

  nmds_pts            <- as.data.frame(scores(nmds_fit, "sites"))
  nmds_pts$stand_type <- sample_meta$stand_type

  # Substrate envfit
  sub_env_df <- cazy_long_v2 %>%
    filter(!is.na(substrate),
           substrate %in% setdiff(names(SUBSTRATE_COLORS_V2), "Unclassified/other")) %>%
    distinct(sample, family, substrate, .keep_all = TRUE) %>%
    mutate(pgc = count / orthodb_geo_mean) %>%
    group_by(sample, substrate) %>%
    summarise(pgc_sum = sum(pgc, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = substrate, values_from = pgc_sum, values_fill = 0)

  sub_env_mat <- as.data.frame(sub_env_df)
  rownames(sub_env_mat) <- sub_env_mat$sample
  sub_env_mat <- sub_env_mat[keep_samps, setdiff(names(sub_env_mat), "sample")]

  set.seed(42)
  env_fit        <- envfit(nmds_fit, sub_env_mat, permutations = 999)
  sig_substrates <- names(which(env_fit$vectors$pvals < 0.05 & env_fit$vectors$r >= 0.15))
  cat("envfit: significant substrates (p<0.05):", paste(sig_substrates, collapse = ", "), "\n")

  # PERMANOVA
  perm_meta <- sample_meta %>%
    mutate(stake = regmatches(sample, regexpr("[0-9]{2}-[0-9]{2}", sample))) %>%
    left_join(stake_data[, c("stake", cov_cols, "ITS_OTU_richness")], by = "stake") %>%
    rename(its_richness = ITS_OTU_richness) %>%
    left_join(its_qpcr,   by = "stake") %>%
    left_join(sap_pct_df, by = "stake")

  all_perm_vars <- c("stand_type", cov_cols, "its_richness", "its_copies", "sap_pct")
  complete_rows <- complete.cases(perm_meta[, all_perm_vars])
  cat("PERMANOVA: using", sum(complete_rows), "of", nrow(perm_meta), "samples (complete cases)\n")

  perm_result <- adonis2(
    pgc_ordi[complete_rows, ] ~ stand_type + pH + CN_ratio + `vwc_2026-06-15` +
      AM_stems + total_basal_area_cm2_per_m2 +
      its_copies + its_richness + sap_pct,
    data         = perm_meta[complete_rows, ],
    method       = "bray",
    permutations = 999,
    by           = "terms"
  )
  cat("\nPERMANOVA (Bray-Curtis, sequential by = 'terms'):\n")
  print(perm_result)

  # Pairwise PERMANOVA via adonis2 (stand type only, Bonferroni correction)
  stand_pairs <- combn(stand_order, 2, simplify = FALSE)
  pw_rows <- lapply(stand_pairs, function(pair) {
    idx       <- which(sample_meta$stand_type %in% pair)
    sub_mat   <- pgc_ordi[idx, , drop = FALSE]
    sub_grp   <- droplevels(sample_meta$stand_type[idx])
    set.seed(42)
    res <- adonis2(sub_mat ~ sub_grp, method = "bray", permutations = 999)
    data.frame(pair  = paste(pair, collapse = "-"),
               R2    = res$R2[1],
               F     = res$F[1],
               p_raw = res$`Pr(>F)`[1])
  })
  pw_df       <- do.call(rbind, pw_rows)
  pw_df$p_adj <- pmin(pw_df$p_raw * nrow(pw_df), 1)   # Bonferroni
  cat("\nPairwise PERMANOVA (Bonferroni):\n")
  print(pw_df)

  pw_pvals  <- setNames(pw_df$p_adj, pw_df$pair)
  stand_cld <- tryCatch(
    multcompLetters(pw_pvals, threshold = 0.05)$Letters,
    error = function(e) setNames(rep("a", length(stand_order)), stand_order)
  )
  cat("CLD:", paste(names(stand_cld), stand_cld, sep = "=", collapse = ", "), "\n")

  # Figure
  open_png(file.path(out_dir, "12b_nmds_annotatedCazymeFamilies.png"),
           width_px = 900, height_px = 900,
           res = plot_resolution)
  minimal_par(mar = c(4.5, 4.5, 3.5, 1.5))

  groups_fac <- factor(nmds_pts$stand_type, levels = stand_order)

  x_range <- range(nmds_pts[, 1])
  y_range <- range(nmds_pts[, 2])
  x_pad   <- diff(x_range) * 0.35
  y_pad   <- diff(y_range) * 0.35

  plot(nmds_pts[, 1], nmds_pts[, 2],
       type = "n",
       xlim = x_range + c(-x_pad, x_pad),
       ylim = y_range + c(-y_pad, y_pad),
       xlab = "NMDS1", ylab = "NMDS2",
       #main = sprintf("CAZyme composition – annotated families  (stress = %.3f)", nmds_fit$stress),
       cex.main = 0.9, cex.lab = 0.85, cex.axis = 0.8,
       bty = "o")

#### editing
  suppressWarnings(ordisurf(nmds_fit, perm_meta$AM_stems, add = TRUE, col = "grey50"))

  points(nmds_pts[, 1], nmds_pts[, 2],
         pch = 16,
         col = STAND_COLORS[as.character(groups_fac)],
         cex = 1)

  ordibar(nmds_fit, groups = groups_fac, kind = "se", col = "grey20", lwd = 4)
  ordibar(nmds_fit, groups = groups_fac, kind = "se",
          col = STAND_COLORS[levels(groups_fac)], lwd = 3, lty = 1)

  # CLD letters at group centroids, colored by stand type
  cent    <- aggregate(nmds_pts[, c("NMDS1", "NMDS2")], list(stand_type = nmds_pts$stand_type), mean)
  y_off   <- diff(range(nmds_pts[, "NMDS2"])) * 0.08
  for (st in stand_order) {
    if (!st %in% names(stand_cld)) next
    cx <- cent$NMDS1[cent$stand_type == st]
    cy <- cent$NMDS2[cent$stand_type == st]
    text(cx, cy + y_off, labels = stand_cld[st],
         col = STAND_COLORS[st], cex = 1.0, font = 2, xpd = NA)
  }

  # if (length(sig_substrates) > 0) {
  #   arr_mul <- ordiArrowMul(env_fit, fill = 0.38)
  #   for (sub in sig_substrates) {
  #     arr <- env_fit$vectors$arrows[sub, ] * arr_mul * env_fit$vectors$r[sub]
  #     col <- SUBSTRATE_COLORS_V2[sub]
  #     if (is.na(col)) col <- "gray50"
  #     arrows(0, 0, arr[1], arr[2],
  #            col = col, lwd = 1.8, length = 0.08, angle = 20)
  #     text(arr[1] * 1.12, arr[2] * 1.12,
  #          labels = sub, col = col, cex = 0.65, font = 2)
  #   }
  # }

  legend("topleft",
         legend = c(unname(STAND_LABELS[stand_order]), "AM stems"),
         col    = c(STAND_COLORS[stand_order], "grey40"),
         pch    = c(rep(16, length(stand_order)), NA),
         lty    = c(rep(NA,  length(stand_order)), 1),
         lwd    = c(rep(NA,  length(stand_order)), 1.5),
         bty    = "n", cex = 0.85, inset = 0.02)

  perm_df  <- as.data.frame(perm_result)
  sig_mask <- !is.na(perm_df[["Pr(>F)"]]) & perm_df[["Pr(>F)"]] < 0.10
  sig_terms <- perm_df[sig_mask, , drop = FALSE]
  if (nrow(sig_terms) > 0) {
    name_map <- c("stand_type" = "stand type", "vwc_2026-06-15" = "VWC", "AM_stems" = "AM stems")
    perm_lines <- sapply(rownames(sig_terms), function(nm) {
      r2       <- round(sig_terms[nm, "R2"], 3)
      pv       <- sig_terms[nm, "Pr(>F)"]
      plab     <- if (pv < 0.001) "< 0.001" else sprintf("%.3f", pv)
      nm_clean <- gsub("`", "", nm)
      disp_nm  <- if (nm_clean %in% names(name_map)) name_map[[nm_clean]] else nm_clean
      sprintf("%s (R²=%.3f, p=%s)", disp_nm, r2, plab)
    })
    perm_text <- paste(c("PERMANOVA", perm_lines), collapse = "\n")
    usr <- par("usr")
    text(x = usr[2] - diff(usr[1:2]) * 0.02,
         y = usr[3] + diff(usr[3:4]) * 0.02,
         labels = perm_text,
         adj = c(1, 0), cex = 0.65, font = 2)
  }

  dev.off()
  cat("NMDS figure written to", file.path(out_dir, "12b_nmds_annotated.png"), "\n")

  # ── CSV outputs ──────────────────────────────────────────────────────────────

  # 1. Omnibus PERMANOVA
  perm_tbl <- as.data.frame(perm_result)
  perm_csv <- data.frame(
    term       = rownames(perm_tbl),
    stress     = round(nmds_fit$stress, 4),
    n_samples  = nrow(pgc_ordi),
    n_families = ncol(pgc_ordi),
    n_permanova_samples = sum(complete_rows),
    df         = perm_tbl$Df,
    SumOfSqs   = round(perm_tbl$SumOfSqs, 4),
    R2         = round(perm_tbl$R2, 4),
    F_stat     = round(perm_tbl$F, 3),
    p_value    = perm_tbl$`Pr(>F)`
  )
  write.csv(perm_csv, file.path(out_dir, "12b_permanova.csv"), row.names = FALSE)

  # 2. Pairwise PERMANOVA with CLD
  pw_csv <- pw_df
  pw_csv$R2    <- round(pw_csv$R2, 4)
  pw_csv$F     <- round(pw_csv$F,  3)
  pw_csv$cld_A <- sapply(strsplit(pw_csv$pair, "-"), function(x) stand_cld[x[1]])
  pw_csv$cld_B <- sapply(strsplit(pw_csv$pair, "-"), function(x) stand_cld[x[2]])
  pw_csv$sig_adj <- pw_csv$p_adj < 0.05
  write.csv(pw_csv, file.path(out_dir, "12b_pairwise_permanova.csv"), row.names = FALSE)

  # 3. Envfit (all substrates)
  ef_csv <- data.frame(
    variable    = rownames(env_fit$vectors$arrows),
    NMDS1_arrow = round(env_fit$vectors$arrows[, 1], 4),
    NMDS2_arrow = round(env_fit$vectors$arrows[, 2], 4),
    r2          = round(env_fit$vectors$r,    4),
    p_value     = env_fit$vectors$pvals,
    significant   = env_fit$vectors$pvals < 0.05,
    passes_filter = env_fit$vectors$pvals < 0.05 & env_fit$vectors$r >= 0.10
  )
  write.csv(ef_csv, file.path(out_dir, "12b_envfit.csv"), row.names = FALSE)

  cat("CSV tables written to", out_dir, "\n")
}
