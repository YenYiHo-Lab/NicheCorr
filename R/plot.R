## =============================================================================
##  Plotting (ggplot2).
## =============================================================================

#' Plot estimated correlation curves
#'
#' @param fit An \code{nc_fit} object, or a data frame from
#'   \code{\link{nc_rho_curve}}.
#' @param xlab Axis label for the covariate.
#' @param ... Passed to \code{\link{nc_rho_curve}}.
#' @return A ggplot.
#' @export
plot_rho_curve <- function(fit, xlab = "Effective niche", ...) {
  cr <- if (inherits(fit, "nc_fit")) nc_rho_curve(fit, ...) else fit
  title <- if (inherits(fit, "nc_fit")) paste(fit$genes, collapse = " - ") else NULL
  p <- ggplot2::ggplot(cr, ggplot2::aes(.data$x, .data$rho, colour = .data$group,
                                        fill = .data$group))
  if (!all(is.na(cr$lower)))
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                  alpha = 0.25, colour = NA)
  p + ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_hline(yintercept = 0, linetype = 3) +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::labs(x = xlab, y = expression(rho), title = title, colour = NULL, fill = NULL) +
    ggplot2::theme_bw() +
    (if (length(unique(cr$group)) == 1L) ggplot2::theme(legend.position = "none") else NULL)
}

#' Map the fitted correlation onto the tissue
#'
#' Colors each index cell by its fitted \eqn{\rho_i} (at its own covariate
#' value, MEMs at their mean) and optionally overlays the niche cells.
#'
#' @param fit An \code{nc_fit} object.
#' @param coords Coordinates of the index cells, rows aligned with the fit.
#' @param niche_coords Optional coordinates of niche cells to overlay.
#' @param size Point size.
#' @return A ggplot.
#' @export
plot_rho_spatial <- function(fit, coords, niche_coords = NULL, size = 0.8) {
  d <- fit$data
  grp <- if (is.null(d$group)) rep("all", d$n) else as.character(d$group)
  rho <- numeric(d$n)
  for (g in unique(grp)) {
    w <- which(grp == g)
    rho[w] <- tanh(.nc_predict_eta(fit, d$x[w], g)$eta)
  }
  df <- data.frame(x = coords[, 1], y = coords[, 2], rho = rho, group = grp)
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y))
  if (!is.null(niche_coords))
    p <- p + ggplot2::geom_point(data = data.frame(x = niche_coords[, 1], y = niche_coords[, 2]),
                                 colour = "grey70", shape = 17, size = size * 0.8, alpha = 0.5)
  p + ggplot2::geom_point(ggplot2::aes(colour = .data$rho, shape = .data$group), size = size) +
    ggplot2::scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                                    limits = c(-1, 1), name = expression(rho)) +
    ggplot2::coord_fixed() + ggplot2::theme_bw() +
    ggplot2::labs(title = paste(fit$genes, collapse = " - "), shape = NULL)
}

#' Volcano-style plot of pair results
#'
#' Plots \eqn{-\log_{10}} adjusted p-value against \eqn{\log_{10}\Delta}AIC
#' (or another effect column), with threshold lines.
#'
#' @param results Output of \code{\link{nc_fit_pairs}}.
#' @param x_col Column for the x-axis (\code{"delta_aic"} is log10-transformed).
#' @param alpha Adjusted p-value threshold.
#' @param x_threshold Threshold on the x-axis scale (manuscript: 2.5 on
#'   \eqn{\log_{10}\Delta}AIC).
#' @return A ggplot.
#' @export
plot_volcano <- function(results, x_col = "delta_aic", alpha = 0.05, x_threshold = NULL) {
  d <- results[!is.na(results$p.adjust) & !is.na(results[[x_col]]), , drop = FALSE]
  xv <- d[[x_col]]
  if (x_col == "delta_aic") { d <- d[xv > 0, , drop = FALSE]; xv <- log10(d[[x_col]]) }
  d$xv <- xv
  d$yv <- -log10(pmax(d$p.adjust, 1e-300))
  d$sig <- d$p.adjust < alpha & (if (is.null(x_threshold)) TRUE else d$xv > x_threshold)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$xv, .data$yv, colour = .data$sig)) +
    ggplot2::geom_point(alpha = 0.7) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"), guide = "none") +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = 2) +
    ggplot2::labs(x = if (x_col == "delta_aic") expression(log[10](Delta * AIC)) else x_col,
                  y = expression(-log[10](p[adjusted]))) + ggplot2::theme_bw()
  if (!is.null(x_threshold)) p <- p + ggplot2::geom_vline(xintercept = x_threshold, linetype = 2)
  p
}

#' Plot MEMs on the tissue
#'
#' @param mem Output of \code{\link{nc_mem}}.
#' @param coords Coordinates, rows aligned with \code{mem}.
#' @param which Which MEMs to show.
#' @param size Point size.
#' @return A ggplot (faceted).
#' @export
plot_mem_maps <- function(mem, coords, which = 1:6, size = 0.4) {
  which <- which[which <= ncol(mem)]
  df <- do.call(rbind, lapply(which, function(j)
    data.frame(x = coords[, 1], y = coords[, 2], value = mem[, j],
               MEM = factor(colnames(mem)[j], levels = colnames(mem)[which]))))
  ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y, colour = .data$value)) +
    ggplot2::geom_point(size = size) + ggplot2::facet_wrap(~MEM) +
    ggplot2::scale_colour_gradient2(low = "blue", mid = "grey95", high = "red") +
    ggplot2::coord_fixed() + ggplot2::theme_void() + ggplot2::theme(legend.position = "none")
}

#' Plot the co-expression network
#'
#' @param graph Output of \code{\link{nc_network}} (an igraph graph).
#' @param ... Passed to \code{igraph::plot.igraph}.
#' @return Called for its side effect.
#' @export
plot_network <- function(graph, ...) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Install igraph")
  w <- igraph::E(graph)$weight
  igraph::plot.igraph(graph, edge.width = 1 + 3 * (w - min(w)) / max(diff(range(w)), 1e-9),
                      vertex.size = 4 + 2 * igraph::V(graph)$degree,
                      vertex.color = "lightsteelblue", vertex.label.color = "black",
                      vertex.label.cex = 0.7, ...)
}
