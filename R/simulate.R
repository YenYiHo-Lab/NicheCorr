## =============================================================================
##  Simulation tools: Gaussian copula with negative-binomial margins.
## =============================================================================

## Fifth-degree polynomial fits to the APOE-S100A6 pair in the CosMx liver data
## (columns: rho, log mu1, log mu2), on the standardized effective-niche scale.
## The rho intercept includes the -0.12 shift used in the power simulations
## (manuscript Eq. 5).
.paper_coefs <- cbind(
  rho = c(0.149145786135383 - 0.12, -0.205487391805232, 0.318846480668921,
          -0.191605235802308, 0.0499356623465093, -0.00510894206532115),
  mu1 = c(3.17214809858552, -0.580810102654731, 0.443512918146227,
          -0.272139771689426, 0.0888237755283316, -0.0110755300475303),
  mu2 = c(2.33533681025248, 0.497098887171185, -1.07990383681603,
          0.763626774031566, -0.192306591775554, 0.0133074947794855))

.poly5 <- function(x, b) drop(outer(x, 0:5, "^") %*% b)

#' Correlation and mean functions used in the manuscript simulations
#'
#' \code{nc_rho_paper(x, lambda)} is \eqn{\tanh[\lambda(0.029 - 0.205x +
#' 0.319x^2 - 0.192x^3 + 0.050x^4 - 0.005x^5)]} (Eq. 5);
#' \code{nc_mu_paper(x, gene)} gives the nonlinear marginal means estimated
#' for APOE (\code{gene = 1}) and S100A6 (\code{gene = 2});
#' \code{nc_mu_sine(x)} is the Type I error mean \eqn{10 + 9\sin(0.2\pi x + 1)}.
#'
#' @param x Effective-niche values (standardized scale; the manuscript uses
#'   \eqn{-0.63} to \eqn{4.2}).
#' @param lambda Signal scale (0 gives the null).
#' @param gene 1 or 2.
#' @name paper_functions
#' @export
nc_rho_paper <- function(x, lambda = 0.9) tanh(lambda * .poly5(x, .paper_coefs[, "rho"]))

#' @rdname paper_functions
#' @export
nc_mu_paper <- function(x, gene = 1L) exp(.poly5(x, .paper_coefs[, c("mu1", "mu2")[gene]]))

#' @rdname paper_functions
#' @export
nc_mu_sine <- function(x) 10 + 9 * sin(0.2 * pi * x + 1)

.rho_shape <- function(shape, x, amp, lambda) {
  u <- (x - min(x)) / max(diff(range(x)), 1e-12)
  switch(shape,
    paper    = nc_rho_paper(x, lambda),
    constant = rep(amp, length(x)),
    linear   = amp * (2 * u - 1),
    unimodal = amp * exp(-((u - 0.5) / 0.18)^2),
    step     = amp * (2 / (1 + exp(-14 * (u - 0.45))) - 1),
    sine     = amp * sin(2 * pi * u),
    stop("Unknown shape: ", shape))
}

## Latent normal -> NB count using the tail that keeps precision.
.latent_to_count <- function(z, mu, size) {
  y <- numeric(length(z)); lo <- z <= 0
  y[lo] <- stats::qnbinom(stats::pnorm(z[lo], log.p = TRUE), size = size,
                          mu = mu[lo], log.p = TRUE)
  y[!lo] <- stats::qnbinom(stats::pnorm(z[!lo], lower.tail = FALSE, log.p = TRUE),
                           size = size, mu = mu[!lo], lower.tail = FALSE, log.p = TRUE)
  y
}

#' Simulate one gene pair with covariate-dependent correlation
#'
#' Draws \eqn{(Y_1, Y_2)} from a Gaussian copula with NB margins,
#' \eqn{\mathrm{Var}(Y_j) = \mu_j + \phi_j\mu_j^2}, where the copula correlation
#' \eqn{\rho(x)} and the means \eqn{\mu_j(x)} vary with the covariate.
#'
#' @param n Number of cells (ignored if \code{x} is given).
#' @param x Covariate values. Default: \code{n} evenly spaced values from
#'   \eqn{-0.63} to \eqn{4.2}, as in the manuscript.
#' @param shape Correlation shape: \code{"paper"} (Eq. 5, scaled by
#'   \code{lambda}), \code{"constant"}, \code{"linear"}, \code{"unimodal"},
#'   \code{"step"} or \code{"sine"} (scaled by \code{amp}), or a function of
#'   \code{x} returning \eqn{\rho}.
#' @param amp Amplitude for the non-paper shapes.
#' @param lambda Signal scale for \code{shape = "paper"}.
#' @param mean \code{"paper"} (nonlinear APOE/S100A6 means), \code{"sine"}
#'   (Type I error setting), \code{"constant"}, or a list of two functions.
#' @param mu_constant Mean used when \code{mean = "constant"}.
#' @param phi Overdispersion of the two genes (manuscript: 1.26, 1.94).
#' @param seed Optional seed.
#' @return Data frame with \code{x}, \code{y1}, \code{y2} and the true
#'   \code{rho}, \code{mu1}, \code{mu2}.
#' @examples
#' s <- nc_simulate_pair(2000, shape = "paper", lambda = 0.9, seed = 1)
#' plot(s$x, s$rho, type = "l")
#' @export
nc_simulate_pair <- function(n = 5000L, x = NULL, shape = "paper", amp = 0.5,
                             lambda = 0.9, mean = "paper", mu_constant = 5,
                             phi = c(1.26, 1.94), seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(x)) x <- seq(-0.63, 4.2, length.out = n)
  n <- length(x)
  rho <- if (is.function(shape)) shape(x) else .rho_shape(shape, x, amp, lambda)
  if (any(abs(rho) >= 1)) stop("|rho| must be below 1")
  mus <- if (is.list(mean)) lapply(mean, function(f) f(x)) else switch(mean,
    paper = list(nc_mu_paper(x, 1), nc_mu_paper(x, 2)),
    sine = list(nc_mu_sine(x), nc_mu_sine(x)),
    constant = list(rep(mu_constant, n), rep(mu_constant, n)),
    stop("Unknown mean: ", mean))
  z1 <- stats::rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * stats::rnorm(n)
  data.frame(x = x,
             y1 = .latent_to_count(z1, mus[[1]], 1 / phi[1]),
             y2 = .latent_to_count(z2, mus[[2]], 1 / phi[2]),
             rho = rho, mu1 = mus[[1]], mu2 = mus[[2]])
}

#' Simulate many genes with a known set of niche-dependent pairs
#'
#' Generates \code{n_genes} genes; a fraction \code{frac_signal} of disjoint
#' gene pairs share a covariate-dependent latent correlation, and all other
#' pairs are independent. Useful for calibration, power and precision-recall
#' checks of \code{\link{nc_screen}} and \code{\link{nc_fit_pairs}}.
#'
#' @inheritParams nc_simulate_pair
#' @param n_genes Number of genes.
#' @param n_signal Number of correlated (disjoint) pairs; default 5\% of all
#'   pairs, capped at \code{n_genes / 2}.
#' @param phi Common overdispersion.
#' @return List with \code{counts} (cells x genes), \code{x} and \code{truth}
#'   (all pairs, with a logical \code{signal} column).
#' @export
nc_simulate_genes <- function(n = 5000L, n_genes = 50L, n_signal = NULL, x = NULL,
                              shape = "paper", amp = 0.5, lambda = 0.9,
                              mean = "paper", mu_constant = 5, phi = 0.4,
                              seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(x)) x <- seq(-0.63, 4.2, length.out = n)
  n <- length(x)
  if (is.null(n_signal)) n_signal <- ceiling(0.05 * choose(n_genes, 2))
  n_signal <- min(n_signal, floor(n_genes / 2))
  perm <- sample(n_genes)
  sig <- data.frame(i = perm[seq_len(n_signal) * 2 - 1], j = perm[seq_len(n_signal) * 2])
  counts <- matrix(0, n, n_genes, dimnames = list(paste0("cell", seq_len(n)),
                                                  paste0("gene", seq_len(n_genes))))
  done <- rep(FALSE, n_genes)
  for (p in seq_len(nrow(sig))) {
    s <- nc_simulate_pair(x = x, shape = shape, amp = amp, lambda = lambda, mean = mean,
                          mu_constant = mu_constant, phi = c(phi, phi))
    counts[, sig$i[p]] <- s$y1; counts[, sig$j[p]] <- s$y2
    done[c(sig$i[p], sig$j[p])] <- TRUE
  }
  for (g in which(!done)) {
    s <- nc_simulate_pair(x = x, shape = "constant", amp = 0, mean = mean,
                          mu_constant = mu_constant, phi = c(phi, phi))
    counts[, g] <- s$y1
  }
  cb <- utils::combn(n_genes, 2)
  truth <- data.frame(gene1 = colnames(counts)[cb[1, ]], gene2 = colnames(counts)[cb[2, ]])
  key <- paste(pmin(sig$i, sig$j), pmax(sig$i, sig$j))
  truth$signal <- paste(cb[1, ], cb[2, ]) %in% key
  list(counts = counts, x = x, truth = truth)
}

#' Simulate a small spatial tissue for examples
#'
#' Places \code{n} cells uniformly on a 10 x 10 field with three cell types
#' (tumor, T cells, fibroblasts) whose proportions change smoothly across
#' the field, so that effective niches vary between tumor cells.
#'
#' @param n Number of cells.
#' @param seed Optional seed.
#' @return List with \code{cells}, a data frame of \code{x}, \code{y},
#'   \code{cell_type}.
#' @export
nc_simulate_tissue <- function(n = 2000L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  cx <- stats::runif(n, 0, 10); cy <- stats::runif(n, 0, 10)
  pT <- 0.05 + 0.4 * stats::plogis((cx - 6) * 1.5) * stats::plogis((cy - 5) * 1.5)
  pF <- 0.05 + 0.35 * stats::plogis((3 - cx) * 1.5)
  u <- stats::runif(n)
  type <- ifelse(u < pT, "T cell", ifelse(u < pT + pF, "fibroblast", "tumor"))
  list(cells = data.frame(x = cx, y = cy, cell_type = type,
                          row.names = paste0("cell", seq_len(n))))
}
