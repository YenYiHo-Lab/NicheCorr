## =============================================================================
##  Moran's eigenvector maps (MEMs) for broad-scale spatial adjustment.
## =============================================================================

.knn <- function(coords, k) {
  if (requireNamespace("RANN", quietly = TRUE))
    return(RANN::nn2(coords, k = k + 1L)$nn.idx[, -1L, drop = FALSE])
  n <- nrow(coords)
  if (n > 20000L) warning("Install RANN for a fast nearest-neighbor search")
  out <- matrix(0L, n, k)
  bs <- max(1L, floor(2e7 / n))
  for (s in seq(1L, n, by = bs)) {
    r <- s:min(n, s + bs - 1L)
    d2 <- outer(coords[r, 1], coords[, 1], "-")^2 + outer(coords[r, 2], coords[, 2], "-")^2
    d2[cbind(seq_along(r), r)] <- Inf
    out[r, ] <- t(apply(d2, 1, function(z) order(z)[seq_len(k)]))
  }
  out
}

#' Moran's eigenvector maps from cell coordinates
#'
#' Builds a symmetric \eqn{k}-nearest-neighbor graph of the cells with binary
#' weights \eqn{\mathbf W}, double-centres it,
#' \eqn{\boldsymbol\Omega = (\mathbf I - \mathbf{11}^\top/n)\mathbf W
#' (\mathbf I - \mathbf{11}^\top/n)}, and returns its leading eigenvectors.
#' Eigenvectors with large positive eigenvalues describe broad-scale positive
#' spatial autocorrelation (MEM1 is the broadest). The same construction is
#' used by \code{adespatial::mem()} with \code{spdep::knn2nb(sym = TRUE)} and
#' binary weights.
#'
#' Compute MEMs on the cells that will be modelled (e.g. the index cell type),
#' in the same row order.
#'
#' @param coords Cell coordinates (first two columns used).
#' @param k Number of nearest neighbors (manuscript: 6).
#' @param n_mem Number of eigenvectors to return.
#' @return A matrix of MEMs (columns \code{MEM1}, ...; each with unit variance)
#'   with attribute \code{eigenvalues}.
#' @details For more than 6,000 cells the RSpectra package is used for a sparse
#'   eigen-decomposition.
#' @examples
#' sim <- nc_simulate_tissue(300, seed = 2)
#' M <- nc_mem(sim$cells[, c("x", "y")], k = 6, n_mem = 10)
#' nc_select_mem(M)
#' @export
nc_mem <- function(coords, k = 6L, n_mem = 30L) {
  coords <- .check_coords(coords)
  n <- nrow(coords)
  nn <- .knn(coords, k)
  i <- rep(seq_len(n), each = k); j <- as.integer(t(nn))
  W <- Matrix::sparseMatrix(i = c(i, j), j = c(j, i), x = 1, dims = c(n, n))
  W@x[] <- 1                                   # symmetric, binary
  n_mem <- min(n_mem, n - 2L)
  cen <- function(v) v - mean(v)
  if (n > 6000L) {
    if (!requireNamespace("RSpectra", quietly = TRUE))
      stop("Install RSpectra to compute MEMs for more than 6,000 cells")
    f <- function(x, args) cen(as.numeric(W %*% cen(x)))
    e <- RSpectra::eigs_sym(f, k = n_mem, which = "LA", n = n)
    vals <- e$values; vecs <- e$vectors
  } else {
    Wd <- as.matrix(W)
    Om <- Wd - rowMeans(Wd)
    Om <- t(t(Om) - colMeans(Om))
    e <- eigen(Om, symmetric = TRUE)
    vals <- e$values[seq_len(n_mem)]; vecs <- e$vectors[, seq_len(n_mem), drop = FALSE]
  }
  keep <- vals > 1e-8
  vecs <- vecs[, keep, drop = FALSE] * sqrt(n)
  colnames(vecs) <- paste0("MEM", seq_len(ncol(vecs)))
  rownames(vecs) <- rownames(coords)
  structure(vecs, eigenvalues = vals[keep], k = k)
}

#' Choose the number of MEMs from the eigenvalue elbow
#'
#' Locates the elbow of the leading MEM eigenvalues as the point farthest from
#' the straight line joining the first and last eigenvalue considered. Always
#' map the retained eigenvectors back onto the tissue
#' (\code{\link{plot_mem_maps}}) to confirm they describe broad-scale structure;
#' the number is chosen per dataset.
#'
#' @param mem Output of \code{\link{nc_mem}}.
#' @param max_mem Number of leading eigenvalues considered.
#' @return An object of class \code{nc_mem_choice} with the elbow \code{n}.
#' @export
nc_select_mem <- function(mem, max_mem = 15L) {
  ev <- attr(mem, "eigenvalues")
  if (is.null(ev)) stop("mem must come from nc_mem()")
  ev <- ev[seq_len(min(max_mem, length(ev)))]
  m <- length(ev); x <- seq_len(m)
  if (m < 3L) return(structure(list(n = m, eigenvalues = ev), class = "nc_mem_choice"))
  num <- abs((ev[m] - ev[1]) * x - (m - 1) * ev + m * ev[1] - ev[m])
  d <- num / sqrt((ev[m] - ev[1])^2 + (m - 1)^2)
  structure(list(n = which.max(d), eigenvalues = ev), class = "nc_mem_choice")
}

#' @export
print.nc_mem_choice <- function(x, ...) {
  cat(sprintf("Elbow at %d MEM(s); leading eigenvalues: %s\n", x$n,
              paste(signif(utils::head(x$eigenvalues, 8), 3), collapse = ", ")))
  invisible(x)
}

#' @export
plot.nc_mem_choice <- function(x, ...) {
  d <- data.frame(MEM = seq_along(x$eigenvalues), eigenvalue = x$eigenvalues)
  ggplot2::ggplot(d, ggplot2::aes(.data$MEM, .data$eigenvalue)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::geom_vline(xintercept = x$n, linetype = 2, colour = "red") +
    ggplot2::labs(x = "MEM", y = "Eigenvalue") + ggplot2::theme_bw()
}
