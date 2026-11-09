# Spatial helpers shared by the spatial checks (17_spatial_*) and the TITAN scripts (21*).

# Spatial blocks: stakes joined by single linkage within block_dist metres share a block.
spatial_blocks <- function(x, y, block_dist = 30) {
  cutree(hclust(dist(cbind(x, y)), method = "single"), h = block_dist)
}

# Moran spectral randomization (singleton method; Wagner & Dray 2015). Expresses a response on
# spatial eigenvectors and flips the sign of each coefficient at random, which breaks its link
# with the taxa but keeps its spatial autocorrelation, unlike free permutation.
spatial_eigenvectors <- function(x, y, weight_range = 60) {
  w <- exp(-as.matrix(dist(cbind(x, y))) / weight_range)
  diag(w) <- 0
  n <- nrow(w)
  centering <- diag(n) - 1 / n
  vectors <- eigen(centering %*% w %*% centering, symmetric = TRUE)$vectors
  # Drop the constant vector, wherever it falls among the positive and negative eigenvalues.
  vectors[, -which.max(abs(colSums(vectors))), drop = FALSE]
}

spatial_randomize <- function(y, eigenvectors) {
  coefs <- as.numeric(crossprod(eigenvectors, y - mean(y)))
  mean(y) + as.numeric(eigenvectors %*% (coefs * sample(c(-1, 1), length(coefs), replace = TRUE)))
}

# Fixed seeds per task keep results independent of the number of cores.
par_tasks <- function(n, FUN, cores) {
  out <- parallel::mclapply(seq_len(n), FUN, mc.cores = cores, mc.preschedule = TRUE, mc.set.seed = FALSE)
  # A killed worker returns NULL, which would otherwise silently shrink the null distribution.
  failed <- vapply(out, function(o) is.null(o) || inherits(o, "try-error"), logical(1))
  if (any(failed)) stop(sum(failed), " parallel task(s) failed; first: ", format(out[[which(failed)[1]]]))
  out
}
