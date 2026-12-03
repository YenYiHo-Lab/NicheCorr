#' NicheCorr: niche-dependent gene co-expression in spatial transcriptomics
#'
#' NicheCorr models the correlation between two genes within an index cell type
#' as a smooth function of the cell's microenvironment,
#' \deqn{\operatorname{arctanh}\{\rho_i(g_1,g_2)\} = \beta_\rho + s_\rho(x_i) +
#'   \mathbf{m}_i^\top\psi_\rho,}
#' under a Gaussian copula with negative-binomial margins whose means are also
#' smooth in \eqn{x_i}.
#'
#' Typical workflow:
#' \enumerate{
#'   \item Build a covariate: \code{\link{nc_effective_niche}} (with
#'     \code{\link{nc_select_bandwidth}}) or \code{\link{nc_thirdgene}}.
#'   \item Optionally build spatial adjustment terms with \code{\link{nc_mem}}
#'     and \code{\link{nc_select_mem}}.
#'   \item Screen many pairs quickly with \code{\link{nc_screen}}, and/or fit
#'     pairs with \code{\link{nc_fit}} / \code{\link{nc_fit_pairs}}.
#'   \item Summarise: \code{\link{nc_rho_curve}}, \code{\link{nc_group_divergence}},
#'     \code{\link{nc_network}}, \code{\link{nc_gene_stats}},
#'     \code{\link{nc_ligand_activity}}, plotting functions \code{plot_*}.
#' }
#'
#' Two engines fit the full model. \code{engine = "native"} is the package's own
#' implementation of the joint penalized likelihood with exact discrete
#' rectangle probabilities (compiled C++). \code{engine = "gjrm"} delegates
#' estimation to the GJRM package (Marra and Radice), which was used for the
#' analyses in the NicheCorr manuscript; it gives chi-square tests for smooth
#' terms based on effective degrees of freedom.
#'
#' @keywords internal
#' @useDynLib NicheCorr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom ggplot2 .data
#' @importFrom Matrix sparseMatrix
#' @importFrom stats p.adjust pchisq pnorm qnorm quantile sd var setNames
"_PACKAGE"
