## =============================================================================
##  Binned Pearson permutation test (Supplementary S2), a model-free comparator.
## =============================================================================

.binned_T <- function(y1, y2, x, L) {
  b <- cut(x, L)
  ok <- !is.na(b)
  s <- rowsum(cbind(1, y1, y2, y1 * y1, y2 * y2, y1 * y2)[ok, , drop = FALSE], b[ok])
  m <- s[, 1]
  cxy <- s[, 6] - s[, 2] * s[, 3] / m
  cxx <- s[, 4] - s[, 2]^2 / m
  cyy <- s[, 5] - s[, 3]^2 / m
  r <- cxy / sqrt(cxx * cyy)
  r <- r[m >= 3 & is.finite(r) & abs(r) < 1]
  if (length(r) < 2L) return(NA_real_)
  z <- atanh(r)
  sum((z - mean(z))^2)
}

#' Binned Pearson permutation test for non-constant correlation
#'
#' Splits cells into \code{L} equally spaced bins of \code{x}, computes the
#' Pearson correlation in each non-empty bin, Fisher-transforms it, and uses
#' the dispersion \eqn{T = \sum_l (z_l - \bar z)^2} as the statistic. The null
#' distribution comes from permuting \code{x} across cells and re-binning.
#' Bins with fewer than three cells or undefined correlation are dropped.
#'
#' @param y1,y2 Expression of the two genes.
#' @param x Covariate.
#' @param L Number of bins (manuscript: 30, see \code{\link{nc_select_bins}}).
#' @param B Number of permutations; \eqn{p = (1 + \#\{T^*_b > T\})/(1 + B)}.
#' @param seed Optional seed.
#' @return List with \code{statistic}, \code{p.value}, \code{L}, \code{B}.
#' @note This test does not adjust for mean trends in \code{x}: permuting
#'   \code{x} also breaks the dependence of the means on \code{x}.
#' @examples
#' s <- nc_simulate_pair(2000, lambda = 0.9, seed = 1)
#' nc_binned_perm_test(s$y1, s$y2, s$x, L = 30, B = 199)$p.value
#' @export
nc_binned_perm_test <- function(y1, y2, x, L = 30L, B = 999L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  T0 <- .binned_T(y1, y2, x, L)
  Tb <- vapply(seq_len(B), function(b) .binned_T(y1, y2, sample(x), L), numeric(1))
  list(statistic = T0, p.value = (1 + sum(Tb > T0, na.rm = TRUE)) / (1 + B),
       L = L, B = B)
}

#' Simulation-based choice of the number of bins
#'
#' Two-stage calibration (Supplementary S2): for each candidate \eqn{L},
#' estimate the Type I error under the null (\eqn{\lambda = 0}) and discard
#' values whose rejection rate at \code{alpha} exceeds \code{alpha}
#' (with a Monte Carlo tolerance \code{tol}); among the survivors pick the
#' \eqn{L} with the highest average power across the alternatives. A
#' Kolmogorov-Smirnov test of uniformity of the null p-values is reported as a
#' diagnostic.
#'
#' The manuscript used 500 replicates, \eqn{L \in \{5, 10, \ldots, 50\}},
#' \eqn{\lambda \in \{0.2, 0.4, 0.6, 0.8\}} and 5,000 cells, which takes hours;
#' the defaults here are smaller.
#'
#' @param L_grid Candidate numbers of bins.
#' @param lambdas Alternative signal scales.
#' @param n_rep Replicates per setting.
#' @param n Cells per replicate.
#' @param B Permutations per test.
#' @param alpha Nominal level.
#' @param tol Allowed Monte Carlo excess over \code{alpha}.
#' @param sim_args Further arguments to \code{\link{nc_simulate_pair}}
#'   (default: the bin-selection design, constant overdispersion 0.4 and the
#'   S100A6 mean for both genes).
#' @param cores Parallel workers (forked).
#' @param seed Seed.
#' @return List with the rejection-rate \code{table}, KS p-values and the
#'   selected \code{L}.
#' @export
nc_select_bins <- function(L_grid = seq(5, 50, by = 5), lambdas = c(0.2, 0.4, 0.6, 0.8),
                           n_rep = 100L, n = 5000L, B = 199L, alpha = 0.05,
                           tol = 0, sim_args = NULL, cores = 1L, seed = 1L) {
  if (is.null(sim_args))
    sim_args <- list(mean = list(function(x) nc_mu_paper(x, 2), function(x) nc_mu_paper(x, 2)),
                     phi = c(0.4, 0.4))
  settings <- expand.grid(rep = seq_len(n_rep), lambda = c(0, lambdas))
  run <- function(s) {
    set.seed(seed + s)
    d <- do.call(nc_simulate_pair, c(list(n = n, shape = "paper",
                                          lambda = settings$lambda[s]), sim_args))
    vapply(L_grid, function(L) nc_binned_perm_test(d$y1, d$y2, d$x, L, B)$p.value, numeric(1))
  }
  if (.Platform$OS.type == "windows") cores <- 1L
  P <- if (cores > 1L) parallel::mclapply(seq_len(nrow(settings)), run, mc.cores = cores) else
       lapply(seq_len(nrow(settings)), run)
  P <- do.call(rbind, P)
  tab <- do.call(rbind, lapply(c(0, lambdas), function(l) {
    rr <- colMeans(P[settings$lambda == l, , drop = FALSE] <= alpha)
    data.frame(L = L_grid, lambda = l, rejection = rr)
  }))
  null_p <- P[settings$lambda == 0, , drop = FALSE]
  ks <- apply(null_p, 2, function(p) suppressWarnings(stats::ks.test(p, "punif")$p.value))
  t1 <- tab$rejection[tab$lambda == 0]
  pw <- tapply(tab$rejection[tab$lambda > 0], tab$L[tab$lambda > 0], mean)
  ok <- L_grid[t1 <= alpha + tol]
  chosen <- if (length(ok)) ok[which.max(pw[as.character(ok)])] else NA
  list(table = tab, ks_p = data.frame(L = L_grid, ks_p = ks), L = chosen,
       null_pvalues = null_p)
}
