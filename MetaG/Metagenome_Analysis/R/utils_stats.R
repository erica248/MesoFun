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

  pw <- result$pw
  nms <- gsub(" / ", "-", pw$contrast)
  pvals <- pw$p.value
  names(pvals) <- nms
  cld <- tryCatch(multcompLetters(pvals, threshold = threshold)$Letters, error = function(e) NULL)
  if (!is.null(cld)) letters[names(cld)] <- unname(cld)

  list(letters = letters, model_type = result$model_type, converged = TRUE, pairwise = pw)
}
