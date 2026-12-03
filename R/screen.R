#' Closed-form genome-wide screen
#'
#' First-order approximation to NicheCorr for screening many gene pairs
#' (Supplementary S4). Each gene's negative-binomial margin is fitted once;
#' each count is summarized by its generalized residual
#' \eqn{\tilde\zeta_{i,g} = E[\zeta_{i,g}\mid Y_{i,g}]} and retained information
#' \eqn{I_{i,g} = E[\tilde\zeta_{i,g}^2]}. For a pair, \eqn{u_i =
#' \tilde\zeta_{i,g_1}\tilde\zeta_{i,g_2}} satisfies \eqn{E[u_i\mid x_i] \approx
#' w_i\rho_i} with \eqn{w_i = I_{i,g_1}I_{i,g_2}}, which gives
#' \itemize{
#'   \item a score test of constant correlation with a sandwich variance,
#'     referred to \eqn{\chi^2_P} (\eqn{P} = number of spline directions), and
#'   \item a penalized correlation curve by the Demmler-Reinsch closed form,
#'     with the smoothing parameter chosen by GCV over 80 values.
#' }
#' Each pair costs two passes over its cells (compiled C++). Use the screen to
#' prioritize pairs, then fit the prioritized pairs with \code{\link{nc_fit}}
#' and report estimates and inference from those fits.
#'
#' @param counts Cells x genes matrix of raw counts (index cells only).
#' @param x Covariate per cell.
#' @param pairs Data frame with columns \code{gene1}, \code{gene2} (names or
#'   indices). Default: all pairs.
#' @param k Spline basis dimension (manuscript: 8, giving \eqn{P = 7}).
#' @param bs Spline basis, \code{"tp"} or \code{"cr"}.
#' @param offset Optional log library-size offset per cell.
#' @param lambda Penalty multiplier for the marginal mean fits.
#' @param curves Also estimate correlation curves and the amplitude
#'   \eqn{A = \max\hat\rho - \min\hat\rho} between the 5th and 95th percentiles
#'   of \code{x}.
#' @param block Pairs processed per block (memory control).
#' @param verbose Print progress.
#' @return Data frame of class \code{nc_screen} with \code{rho0},
#'   \code{statistic}, \code{df}, \code{p.value}, \code{p.adjust} (BH),
#'   \code{amplitude}, \code{edf}, \code{status}; ordered by \code{p.adjust}
#'   then decreasing amplitude. Attributes keep what
#'   \code{\link{nc_screen_curve}} needs.
#' @section Limits: first order in \eqn{\rho} (slightly biased and conservative
#'   when \eqn{|\rho|} is large); gene-level fits are treated as known; no MEM
#'   terms or groups; cells are assumed independent.
#' @examples
#' sim <- nc_simulate_genes(n = 800, n_genes = 12, seed = 4)
#' scr <- nc_screen(sim$counts, sim$x)
#' head(scr)
#' @export
nc_screen <- function(counts, x, pairs = NULL, k = 8L, bs = "tp", offset = NULL,
                      lambda = 1, curves = TRUE, block = 5000L, verbose = FALSE) {
  counts <- as.matrix(counts)
  if (is.null(colnames(counts))) colnames(counts) <- paste0("gene", seq_len(ncol(counts)))
  gn <- colnames(counts)
  if (is.null(pairs)) {
    cb <- utils::combn(ncol(counts), 2)
    pp <- data.frame(i = cb[1, ], j = cb[2, ])
  } else {
    pp <- data.frame(i = .gene_index(pairs$gene1, gn), j = .gene_index(pairs$gene2, gn))
  }
  st <- ncj_setup(x, mem = NULL, k = k, bs = bs)
  res <- ncj_screen(counts, pp, st, lambda = lambda, offset = offset, block = block,
                    verbose = verbose)
  gs <- attr(res, "gene_status")
  out <- data.frame(gene1 = gn[res$i], gene2 = gn[res$j], rho0 = res$rho0,
                    statistic = res$statistic, df = res$df, p.value = res$p.value,
                    p.adjust = res$p.adjust, status = res$status)
  R <- attr(res, "R"); V <- attr(res, "V")
  if (curves) {
    ok <- which(out$status == "ok")
    out$amplitude <- NA_real_; out$edf <- NA_real_
    if (length(ok)) {
      cf <- ncj_screen_curve(R, V, pp[ok, , drop = FALSE], st)
      xs <- seq(stats::quantile(x, 0.05), stats::quantile(x, 0.95), length.out = 100)
      rh <- ncj_screen_curve_predict(cf, st, xs)
      out$amplitude[ok] <- apply(rh, 2, function(z) diff(range(z)))
      out$edf[ok] <- cf$edf
    }
  }
  amp <- if (is.null(out$amplitude)) rep(0, nrow(out)) else
         ifelse(is.na(out$amplitude), 0, out$amplitude)
  ord <- order(out$p.adjust, -amp)
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  structure(out, class = c("nc_screen", "data.frame"), setup = st, R = R, V = V,
            genes = gn, gene_status = gs)
}

.gene_index <- function(g, names) {
  if (is.numeric(g)) return(as.integer(g))
  i <- match(as.character(g), names)
  if (anyNA(i)) stop("Unknown gene(s): ", paste(utils::head(g[is.na(i)], 5), collapse = ", "))
  i
}

#' First-order correlation curves from a screen
#'
#' @param screen Output of \code{\link{nc_screen}} with \code{curves = TRUE}.
#' @param gene1,gene2 The pair(s) to predict (vectors of equal length).
#' @param x Covariate values; default 100 values between the 5th and 95th
#'   percentiles.
#' @return Data frame with \code{gene1}, \code{gene2}, \code{x}, \code{rho}.
#' @export
nc_screen_curve <- function(screen, gene1, gene2, x = NULL) {
  st <- attr(screen, "setup"); R <- attr(screen, "R"); V <- attr(screen, "V")
  if (is.null(R)) stop("Run nc_screen(curves = TRUE)")
  gn <- attr(screen, "genes")
  if (is.null(x)) x <- seq(stats::quantile(st$x, 0.05), stats::quantile(st$x, 0.95),
                           length.out = 100)
  pp <- data.frame(i = .gene_index(gene1, gn), j = .gene_index(gene2, gn))
  cf <- ncj_screen_curve(R, V, pp, st)
  rh <- ncj_screen_curve_predict(cf, st, x)
  do.call(rbind, lapply(seq_len(nrow(pp)), function(p)
    data.frame(gene1 = gn[pp$i[p]], gene2 = gn[pp$j[p]], x = x, rho = rh[, p])))
}
