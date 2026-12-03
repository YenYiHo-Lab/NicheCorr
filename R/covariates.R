## =============================================================================
##  Microenvironment covariates: effective niche (Eq. 6), bandwidth selection,
##  and the kernel-weighted expression of a third gene in neighboring cells
##  (Eq. 7).
## =============================================================================

## Gaussian kernel sums from source cells to target cells, computed in blocks
## so memory stays bounded: returns list(sum = targets x ncol(values) matrix of
## sum_k K(d) * v, w = row sums of K). Kernel K(d) = exp(-d^2 / sigma^2).
## Weights below `cutoff` are set to zero. If `same` is TRUE, targets and
## sources are the same cells and a cell does not contribute to itself.
.kernel_sums <- function(target, source, values, sigma, cutoff = 0, same = FALSE,
                         target_idx = NULL, block_elems = 2e7) {
  target <- as.matrix(target); source <- as.matrix(source)
  values <- as.matrix(values)
  nt <- nrow(target); ns <- nrow(source)
  out <- matrix(0, nt, ncol(values), dimnames = list(rownames(target), colnames(values)))
  wsum <- numeric(nt)
  bs <- max(1L, floor(block_elems / max(ns, 1L)))
  for (start in seq(1L, nt, by = bs)) {
    rows <- start:min(nt, start + bs - 1L)
    d2 <- outer(target[rows, 1], source[, 1], "-")^2 +
          outer(target[rows, 2], source[, 2], "-")^2
    K <- exp(-d2 / sigma^2)
    if (cutoff > 0) K[K < cutoff] <- 0
    if (same) {
      self <- if (is.null(target_idx)) rows else target_idx[rows]
      K[cbind(seq_along(rows), self)] <- 0
    }
    out[rows, ] <- K %*% values
    wsum[rows] <- rowSums(K)
  }
  list(sum = out, w = wsum)
}

.check_coords <- function(coords) {
  coords <- as.matrix(coords)
  if (ncol(coords) < 2L || !is.numeric(coords) || anyNA(coords))
    stop("coords must be a numeric matrix or data frame with (x, y) in the first two columns")
  coords[, 1:2, drop = FALSE]
}

#' Effective niche composition
#'
#' Computes, for every cell \eqn{i}, the kernel-weighted abundance of each cell
#' type in its neighborhood (manuscript Eq. 6),
#' \deqn{E_{i,t} = \sum_{i' \ne i} K_\sigma(d_{i,i'})\,\mathbf{1}(T_{i'} = t),
#'   \qquad K_\sigma(d) = \exp(-d^2/\sigma^2),}
#' and, by default, standardizes each column across the index cells (centred
#' to mean 0, scaled to SD 1), following Niche-DE.
#'
#' @param coords Numeric matrix or data frame of cell coordinates; the first
#'   two columns are used. Rownames, if present, are kept as cell names.
#' @param cell_type Vector of cell-type labels, one per row of \code{coords}.
#' @param sigma Kernel bandwidth, in the units of \code{coords}. Choose it with
#'   \code{\link{nc_select_bandwidth}}.
#' @param niche_types Cell types to compute abundances for (default: all).
#' @param index Optional logical or integer vector selecting the index cells
#'   (rows) to return. All cells always contribute as neighbors.
#' @param standardize Standardize each column across the returned index cells.
#' @param cutoff Kernel weights below this value are set to zero.
#' @return A numeric matrix with one row per index cell and one column per
#'   niche cell type. Attributes \code{sigma}, \code{center} and \code{scale}
#'   record the settings.
#' @examples
#' sim <- nc_simulate_tissue(400, seed = 1)
#' E <- nc_effective_niche(sim$cells[, c("x", "y")], sim$cells$cell_type,
#'                         sigma = 1, index = sim$cells$cell_type == "tumor")
#' head(E)
#' @export
nc_effective_niche <- function(coords, cell_type, sigma, niche_types = NULL,
                               index = NULL, standardize = TRUE, cutoff = 0) {
  coords <- .check_coords(coords)
  if (length(cell_type) != nrow(coords)) stop("cell_type must have one entry per cell")
  if (length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) stop("sigma must be one positive number")
  cell_type <- as.character(cell_type)
  if (is.null(niche_types)) niche_types <- sort(unique(cell_type))
  ind <- vapply(niche_types, function(t) as.numeric(cell_type == t), numeric(nrow(coords)))
  ind <- matrix(ind, nrow(coords), dimnames = list(NULL, niche_types))
  idx <- if (is.null(index)) seq_len(nrow(coords)) else
         if (is.logical(index)) which(index) else as.integer(index)
  ks <- .kernel_sums(coords[idx, , drop = FALSE], coords, ind, sigma, cutoff,
                     same = TRUE, target_idx = idx)
  E <- ks$sum
  rownames(E) <- rownames(coords)[idx]
  ctr <- scl <- NULL
  if (standardize) {
    ctr <- colMeans(E); scl <- apply(E, 2, stats::sd)
    scl[scl == 0] <- 1
    E <- sweep(sweep(E, 2, ctr, "-"), 2, scl, "/")
  }
  structure(E, sigma = sigma, center = ctr, scale = scl)
}

#' Choose the kernel bandwidth by cosine distance
#'
#' Computes the unstandardized effective niche (or any kernel-weighted
#' covariate) at each candidate bandwidth, flattens each matrix to a vector and
#' measures its cosine distance to the matrix at the largest bandwidth. The
#' selected bandwidth is the smallest one whose distance falls below
#' \code{threshold}: beyond it, widening the kernel no longer changes the
#' spatial pattern. Inspect the distribution of the covariate across
#' bandwidths (\code{plot = TRUE}) to confirm the choice does not over-smooth.
#'
#' @inheritParams nc_effective_niche
#' @param sigmas Increasing vector of candidate bandwidths.
#' @param threshold Cosine-distance threshold (manuscript: 0.1).
#' @param n_sample Number of randomly sampled index cells used for speed
#'   (\code{NULL} uses all).
#' @param seed Seed for the subsample.
#' @return A list with \code{table} (bandwidth, cosine distance) and the
#'   selected \code{sigma}; class \code{nc_bandwidth}, with a \code{plot}
#'   method.
#' @examples
#' sim <- nc_simulate_tissue(400, seed = 1)
#' bw <- nc_select_bandwidth(sim$cells[, c("x", "y")], sim$cells$cell_type,
#'                           sigmas = c(0.25, 0.5, 1, 2, 4))
#' bw$sigma
#' @export
nc_select_bandwidth <- function(coords, cell_type, sigmas, niche_types = NULL,
                                index = NULL, threshold = 0.1, n_sample = 5000L,
                                seed = 1L) {
  coords <- .check_coords(coords)
  sigmas <- sort(unique(sigmas))
  if (length(sigmas) < 2L) stop("Supply at least two candidate bandwidths")
  idx <- if (is.null(index)) seq_len(nrow(coords)) else
         if (is.logical(index)) which(index) else as.integer(index)
  if (!is.null(n_sample) && length(idx) > n_sample) {
    set.seed(seed); idx <- sort(sample(idx, n_sample))
  }
  mats <- lapply(sigmas, function(s)
    nc_effective_niche(coords, cell_type, s, niche_types, idx, standardize = FALSE))
  ref <- as.numeric(mats[[length(mats)]])
  cosd <- vapply(mats, function(m) {
    v <- as.numeric(m)
    1 - sum(v * ref) / sqrt(sum(v^2) * sum(ref^2))
  }, numeric(1))
  below <- which(cosd < threshold)
  chosen <- sigmas[min(below)]
  structure(list(table = data.frame(sigma = sigmas, cosine_distance = cosd),
                 sigma = chosen, threshold = threshold,
                 niche = stats::setNames(mats, sigmas)),
            class = "nc_bandwidth")
}

#' @export
print.nc_bandwidth <- function(x, ...) {
  print(x$table, row.names = FALSE)
  cat(sprintf("Selected sigma = %g (smallest with cosine distance < %g)\n",
              x$sigma, x$threshold))
  invisible(x)
}

#' @export
plot.nc_bandwidth <- function(x, ...) {
  ggplot2::ggplot(x$table, ggplot2::aes(.data$sigma, .data$cosine_distance)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::geom_hline(yintercept = x$threshold, linetype = 2) +
    ggplot2::geom_vline(xintercept = x$sigma, linetype = 3, colour = "red") +
    ggplot2::labs(x = expression(sigma), y = "Cosine distance to largest bandwidth") +
    ggplot2::theme_bw()
}

#' Kernel-weighted expression of a third gene in neighboring cells
#'
#' For each index cell \eqn{i} and a neighboring cell type \eqn{t}, computes
#' (manuscript Eq. 7)
#' \deqn{\bar Y_{i,g_3} = \frac{\sum_{i':T_{i'}=t} K_\sigma(d_{i,i'})\,Y_{i',g_3}}
#'   {\sum_{i':T_{i'}=t} K_\sigma(d_{i,i'})},}
#' the local, normalized kernel average of gene \eqn{g_3} among nearby cells of
#' type \eqn{t}.
#'
#' @param coords Coordinates of all cells (first two columns used).
#' @param cell_type Cell-type labels, one per cell.
#' @param expr Counts or normalized expression for the candidate third genes:
#'   a cells x genes matrix (rows aligned with \code{coords}).
#' @param niche_type The neighboring cell type \eqn{t} (e.g. "Fibroblasts").
#' @param sigma Kernel bandwidth.
#' @param index Index cells to return (logical or integer).
#' @param cutoff Kernel weights below this value are set to zero; index cells
#'   with no type-\eqn{t} weight are returned as \code{NA}.
#' @return Matrix: index cells x genes.
#' @seealso \code{\link{nc_filter_thirdgenes}}
#' @export
nc_thirdgene <- function(coords, cell_type, expr, niche_type, sigma, index = NULL,
                         cutoff = 0) {
  coords <- .check_coords(coords)
  expr <- as.matrix(expr)
  if (nrow(expr) != nrow(coords)) stop("expr must have one row per cell")
  src <- which(as.character(cell_type) == niche_type)
  if (!length(src)) stop("No cells of type ", niche_type)
  idx <- if (is.null(index)) seq_len(nrow(coords)) else
         if (is.logical(index)) which(index) else as.integer(index)
  ks <- .kernel_sums(coords[idx, , drop = FALSE], coords[src, , drop = FALSE],
                     expr[src, , drop = FALSE], sigma, cutoff)
  out <- ks$sum / ks$w
  out[ks$w <= 0, ] <- NA
  rownames(out) <- rownames(coords)[idx]
  attr(out, "sigma") <- sigma
  out
}

#' Keep third genes expressed around enough index cells of every group
#'
#' Retains candidate genes for which at least \code{min_frac} of the index
#' cells in every group have a niche value above \code{threshold}
#' (manuscript: 0.1 and 10\%).
#'
#' @param Ybar Output of \code{\link{nc_thirdgene}}.
#' @param group Optional group label per index cell.
#' @param threshold Expression threshold.
#' @param min_frac Minimum fraction of index cells per group.
#' @return Character vector of retained gene names.
#' @export
nc_filter_thirdgenes <- function(Ybar, group = NULL, threshold = 0.1, min_frac = 0.1) {
  if (is.null(group)) group <- rep("all", nrow(Ybar))
  keep <- apply(Ybar, 2, function(v)
    all(tapply(v > threshold, group, function(z) mean(z, na.rm = TRUE)) >= min_frac))
  colnames(Ybar)[keep]
}
