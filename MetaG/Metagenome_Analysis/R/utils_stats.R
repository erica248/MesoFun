# Parametric significance testing for count data: zero-inflated negative binomial GLM
# (glmmTMB, nbinom2 + ziformula = ~1) with Tukey-adjusted pairwise post-hoc contrasts
# via emmeans, converted to a compact letter display via multcompView. Falls back to
# a plain (non-zero-inflated) NB GLM if the zero-inflated fit fails to converge.
#
# Tukey's adjustment already controls the family-wise error rate across all pairwise
# contrasts, so there's no separate omnibus-test gate before running post-hoc (unlike
# a rank-based Kruskal-Wallis + Dunn approach) — the adjusted pairwise p-values are
# used directly.
suppressMessages({
  library(glmmTMB)
  library(emmeans)
  library(multcompView)
})

glmm_nb_cld <- function(values, groups, group_order, threshold = 0.05) {
  groups <- factor(groups, levels = group_order)
  d <- data.frame(value = values, group = groups)
  letters <- setNames(rep("a", length(group_order)), group_order)

  fit_and_test <- function(ziform) {
    m <- glmmTMB(value ~ group, ziformula = ziform, family = nbinom2, data = d)
    emm <- emmeans(m, ~ group)
    pw <- as.data.frame(pairs(emm, adjust = "tukey"))
    list(model = m, pw = pw)
  }

  result <- tryCatch(suppressWarnings(fit_and_test(~1)), error = function(e) NULL)
  model_type <- "nbinom2+zi"
  if (is.null(result)) {
    result <- tryCatch(suppressWarnings(fit_and_test(~0)), error = function(e) NULL)
    model_type <- "nbinom2"
  }
  if (is.null(result)) {
    return(list(letters = letters, model_type = "failed", converged = FALSE))
  }

  pw <- result$pw
  nms <- gsub(" - ", "-", pw$contrast)
  pvals <- pw$p.value
  names(pvals) <- nms
  cld <- tryCatch(multcompLetters(pvals, threshold = threshold)$Letters, error = function(e) NULL)
  if (!is.null(cld)) letters[names(cld)] <- unname(cld)

  list(letters = letters, model_type = model_type, converged = TRUE, pairwise = pw)
}

# Gaussian LM with Tukey-adjusted pairwise contrasts via emmeans.
# Same return structure as tweedie_cld / glmm_nb_cld.
gaussian_cld <- function(values, groups, group_order, threshold = 0.05) {
  groups <- factor(groups, levels = group_order)
  d <- data.frame(value = values, group = groups)
  letters <- setNames(rep("a", length(group_order)), group_order)

  result <- tryCatch(suppressWarnings({
    m   <- lm(value ~ group, data = d)
    emm <- emmeans(m, ~ group)
    pw  <- as.data.frame(pairs(emm, adjust = "tukey"))
    list(m = m, pw = pw)
  }), error = function(e) NULL)

  if (is.null(result)) {
    return(list(letters = letters, model_type = "failed", converged = FALSE))
  }

  # Omnibus F-test from ANOVA table
  aov_tbl <- tryCatch(anova(result$m), error = function(e) NULL)
  omnibus <- if (!is.null(aov_tbl))
    list(stat = aov_tbl$`F value`[1], stat_type = "F",
         df1 = aov_tbl$Df[1], df2 = aov_tbl$Df[2],
         p   = aov_tbl$`Pr(>F)`[1])
  else list(stat = NA_real_, stat_type = "F", df1 = NA_real_, df2 = NA_real_, p = NA_real_)

  pw    <- result$pw
  nms   <- gsub(" - ", "-", pw$contrast)
  pvals <- pw$p.value
  names(pvals) <- nms
  cld <- tryCatch(multcompLetters(pvals, threshold = threshold)$Letters,
                  error = function(e) NULL)
  if (!is.null(cld)) letters[names(cld)] <- unname(cld)

  list(letters = letters, model_type = "gaussian", converged = TRUE,
       pairwise = pw, omnibus = omnibus)
}

# Diagnostic dispatcher: runs Shapiro-Wilk + zero-% check and routes to
# tweedie_cld() or gaussian_cld() accordingly.
# zero_thresh: proportion of zeros above which Tweedie is used (default 0.15).
# sw_alpha:    Shapiro-Wilk p threshold below which Tweedie is used (default 0.05).
auto_cld <- function(values, groups, group_order,
                     zero_thresh = 0.15, sw_alpha = 0.05, threshold = 0.05) {
  zero_pct <- mean(values == 0, na.rm = TRUE)
  # Test residuals of a preliminary LM (matching script-17 logic: SW on model
  # residuals, not raw data, so between-group structure doesn't inflate skew).
  m0   <- tryCatch(lm(values ~ factor(groups, levels = group_order)), error = function(e) NULL)
  sw_p <- if (!is.null(m0)) tryCatch(shapiro.test(residuals(m0))$p.value, error = function(e) 1) else 1
  if (zero_pct > zero_thresh || sw_p < sw_alpha) {
    tweedie_cld(values, groups, group_order, threshold)
  } else {
    gaussian_cld(values, groups, group_order, threshold)
  }
}

# Tweedie GLM (compound-Poisson-Gamma) for continuous zero-inflated pseudo-genome counts.
# values: numeric vector of pseudo-genome counts (count / geo_mean; >=0, possibly 0-inflated)
# Returns same structure as glmm_nb_cld().
tweedie_cld <- function(values, groups, group_order, threshold = 0.05) {
  groups <- factor(groups, levels = group_order)
  d <- data.frame(value = values, group = groups)
  letters <- setNames(rep("a", length(group_order)), group_order)

  result <- tryCatch(suppressWarnings({
    m <- glmmTMB(value ~ group, family = tweedie(link = "log"), data = d)
    emm <- emmeans(m, ~ group, type = "response")
    pw  <- as.data.frame(pairs(emm, adjust = "tukey"))
    list(model = m, pw = pw, model_type = "tweedie")
  }), error = function(e) NULL)

  if (is.null(result)) {
    # Fallback: round pgc to integer counts and use ZINB
    raw_approx <- round(values * mean(values[values > 0], na.rm = TRUE) /
                          mean(values, na.rm = TRUE) * length(values))
    fb <- tryCatch(suppressWarnings(glmm_nb_cld(raw_approx, groups, group_order, threshold)),
                   error = function(e) NULL)
    if (!is.null(fb) && fb$converged) {
      fb$model_type <- paste0("fallback_", fb$model_type)
      return(fb)
    }
    return(list(letters = letters, model_type = "failed", converged = FALSE))
  }

  # Omnibus LRT: full vs. intercept-only
  m_null <- tryCatch(suppressWarnings(
    glmmTMB(value ~ 1, family = tweedie(link = "log"), data = d)
  ), error = function(e) NULL)
  omnibus <- if (!is.null(m_null)) {
    lrt <- tryCatch(anova(m_null, result$model), error = function(e) NULL)
    if (!is.null(lrt))
      list(stat = lrt$Chisq[2], stat_type = "chi-sq",
           df1 = lrt$Df[2], df2 = NA_real_, p = lrt$`Pr(>Chisq)`[2])
    else list(stat = NA_real_, stat_type = "chi-sq", df1 = NA_real_, df2 = NA_real_, p = NA_real_)
  } else   list(stat = NA_real_, stat_type = "chi-sq", df1 = NA_real_, df2 = NA_real_, p = NA_real_)

  pw <- result$pw
  nms <- gsub(" / ", "-", pw$contrast)
  pvals <- pw$p.value
  names(pvals) <- nms
  cld <- tryCatch(multcompLetters(pvals, threshold = threshold)$Letters, error = function(e) NULL)
  if (!is.null(cld)) letters[names(cld)] <- unname(cld)

  list(letters = letters, model_type = result$model_type, converged = TRUE,
       pairwise = pw, omnibus = omnibus)
}
