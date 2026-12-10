## =============================================================================
##  User-facing model fitting: nc_fit(), nc_fit_pairs(), curves and summaries.
## =============================================================================

.nc_prepare <- function(y1, y2, x, group, mem) {
  n <- length(x)
  if (length(y1) != n || length(y2) != n) stop("y1, y2 and x must have the same length")
  if (any(!is.finite(x))) stop("x must be finite")
  for (y in list(y1, y2))
    if (any(!is.finite(y)) || any(y < 0) || any(y != floor(y)))
      stop("Counts must be nonnegative integers")
  if (!is.null(group)) {
    if (length(group) != n || anyNA(group)) stop("group must have one non-missing label per cell")
    group <- if (is.factor(group)) droplevels(group) else factor(group)
    if (nlevels(group) < 2L) group <- NULL
  }
  if (!is.null(mem)) {
    mem <- as.matrix(mem)
    if (nrow(mem) != n || anyNA(mem)) stop("mem must have one complete row per cell")
    colnames(mem) <- paste0("MEM", seq_len(ncol(mem)))
  }
  list(y1 = as.numeric(y1), y2 = as.numeric(y2), x = as.numeric(x), group = group,
       mem = mem, n = n)
}

#' Fit the NicheCorr model to one gene pair
#'
#' Fits the Gaussian-copula model with negative-binomial margins in which the
#' copula correlation and both marginal means are smooth functions of a
#' cell-level covariate \eqn{x_i} (effective niche or third-gene expression),
#' optionally with Moran eigenvector maps (MEMs) as linear covariates and
#' group-specific deviation smooths (manuscript Eqs. 8-13). The model is
#' estimated with \code{GJRM::gjrm()}, with automatic smoothing-parameter
#' selection and chi-square tests on effective degrees of freedom:
#' \deqn{\operatorname{arctanh}\rho_i = \beta_\rho + \sum_{q\ge 2}\beta_{\rho,q}
#'  1(\gamma_i=q) + s_{\rho,1}(x_i) + \sum_{q \ge 2}\xi_q(x_i)1(\gamma_i=q) +
#'  \mathbf m_i^\top\psi_\rho,}
#' \deqn{\log\mu_{i,g_j} = \beta_{\mu,g_j} + \ldots \textrm{(same terms)}.}
#'
#' @param y1,y2 Raw counts of the two genes in the index cells.
#' @param x Covariate for each index cell (e.g. a column of
#'   \code{\link{nc_effective_niche}}).
#' @param group Optional subtype label per cell. With two or more groups the
#'   model includes group-specific deviation smooths and the test compares the
#'   correlation trajectories (the first factor level is the reference).
#' @param mem Optional matrix of MEMs (\code{\link{nc_mem}}), entered as linear
#'   terms in all three predictors.
#' @param k Spline basis dimension (manuscript: 8).
#' @param bs Spline basis: \code{"tp"} (thin plate) or \code{"cr"}.
#' @param null_model Also fit the constant-correlation (or common-trajectory)
#'   null model and report \eqn{\Delta}AIC.
#' @param genes Optional names of the two genes, stored for reporting.
#' @param infl_fac Sequence of \code{infl.fac} values tried in
#'   turn until the fit converges (GJRM's smoothing-parameter inflation factor).
#' @param gjrm_args Further arguments passed to
#'   \code{GJRM::gjrm()}.
#' @return An object of class \code{nc_fit}.
#' @details
#' \strong{Test.} With one group the null hypothesis is that the correlation is
#' constant in \eqn{x} (\eqn{s_\rho \equiv 0}); with groups it is that each
#' non-reference group shares the reference trajectory (\eqn{\xi_q \equiv 0}).
#' The reported test is the chi-square statistic of the corresponding smooth
#' term(s) of the correlation equation; with more than one non-reference group
#' the term with the smallest p-value is reported and all terms are kept in
#' \code{$terms}.
#' @examples
#' \donttest{
#' sim <- nc_simulate_pair(x = seq(0, 1, length.out = 600), shape = "sine",
#'                         amp = 0.5, mean = "constant", mu_constant = 5, seed = 3)
#' if (requireNamespace("GJRM", quietly = TRUE)) {
#'   fit <- nc_fit(sim$y1, sim$y2, sim$x)
#'   fit
#'   head(nc_rho_curve(fit))
#' }
#' }
#' @export
nc_fit <- function(y1, y2, x, group = NULL, mem = NULL, k = 8L, bs = "tp",
                   null_model = TRUE, genes = c("gene1", "gene2"),
                   infl_fac = c(1, 2, 3, 4), gjrm_args = list()) {
  d <- .nc_prepare(y1, y2, x, group, mem)
  fit <- .fit_gjrm(d, k, bs, null_model, infl_fac, gjrm_args)
  fit$genes <- genes
  fit$data <- d
  fit$k <- k; fit$bs <- bs
  class(fit) <- "nc_fit"
  fit$delta_rho <- .nc_delta_rho(fit)
  fit
}

## ---- GJRM fit ------------------------------------------------------------------

.gjrm_formulas <- function(grouped, mem_names, k, bs, null = FALSE) {
  sm <- sprintf("s(x, k = %d, bs = '%s')", k, bs)
  dev <- sprintf("s(x, by = ogroup, k = %d, bs = '%s')", k, bs)
  mean_terms <- c(if (grouped) "group", sm, if (grouped) dev, mem_names)
  rho_terms <- if (!null) mean_terms else
               if (grouped) c("group", sm, mem_names) else c("1", mem_names)
  list(stats::as.formula(paste("y1 ~", paste(mean_terms, collapse = " + "))),
       stats::as.formula(paste("y2 ~", paste(mean_terms, collapse = " + "))),
       ~ 1, ~ 1,
       stats::as.formula(paste("~", paste(rho_terms, collapse = " + "))))
}

.gjrm_once <- function(eq, dat, infl_fac, gjrm_args) {
  if (!requireNamespace("GJRM", quietly = TRUE))
    stop("nc_fit() needs the GJRM package: install.packages('GJRM')")
  args <- c(list(formula = eq, data = dat, copula = "N", model = "B",
                 margins = c("NBI", "NBI")), gjrm_args)
  if ("gamlssfit" %in% names(formals(GJRM::gjrm)) && is.null(args$gamlssfit))
    args$gamlssfit <- TRUE                     # GJRM < 0.2-6.6
  last_err <- NULL
  for (f in infl_fac) {
    args$infl.fac <- f
    obj <- tryCatch(suppressWarnings(do.call(GJRM::gjrm, args)),
                    error = function(e) { last_err <<- conditionMessage(e); NULL })
    if (is.null(obj)) next
    ok <- isTRUE(obj$fit$converged) && max(abs(obj$fit$gradient)) < 10 &&
      tryCatch(min(eigen(obj$fit$hessian, symmetric = TRUE, only.values = TRUE)$values) > 0,
               error = function(e) FALSE)
    if (ok) return(list(obj = obj, infl_fac = f, converged = TRUE))
  }
  if (exists("obj") && !is.null(obj))
    return(list(obj = obj, infl_fac = utils::tail(infl_fac, 1), converged = FALSE))
  stop("GJRM failed for every infl_fac value: ", last_err)
}

.fit_gjrm <- function(d, k, bs, null_model, infl_fac, gjrm_args) {
  dat <- data.frame(y1 = d$y1, y2 = d$y2, x = d$x)
  grouped <- !is.null(d$group)
  if (grouped) {
    dat$group <- d$group
    dat$ogroup <- factor(d$group, levels = levels(d$group), ordered = TRUE)
  }
  mem_names <- character(0)
  if (!is.null(d$mem)) { dat <- cbind(dat, d$mem); mem_names <- colnames(d$mem) }
  full <- .gjrm_once(.gjrm_formulas(grouped, mem_names, k, bs), dat, infl_fac, gjrm_args)
  tab <- summary(full$obj)$tableNP5
  rows <- if (grouped) grep(":ogroup", rownames(tab), fixed = TRUE) else
          which(rownames(tab) == rownames(tab)[1])
  terms <- as.data.frame(tab[rows, , drop = FALSE])
  best <- which.min(terms[, 4])
  test <- data.frame(statistic = terms[best, 3], df = terms[best, 1],
                     p.value = terms[best, 4], term = rownames(terms)[best])
  out <- list(fit = full$obj, test = test, terms = terms,
              converged = full$converged, infl_fac = full$infl_fac,
              aic = stats::AIC(full$obj), loglik = as.numeric(stats::logLik(full$obj)),
              mem_names = mem_names, grouped = grouped)
  if (null_model) {
    nul <- tryCatch(.gjrm_once(.gjrm_formulas(grouped, mem_names, k, bs, null = TRUE),
                               dat, infl_fac, gjrm_args), error = function(e) NULL)
    if (!is.null(nul)) {
      out$null_fit <- nul$obj
      out$delta_aic <- stats::AIC(nul$obj) - out$aic
    }
  }
  out
}

## ---- Curves and summaries -------------------------------------------------------

#' Estimated correlation curve
#'
#' Predicts \eqn{\rho(x)} with pointwise confidence intervals (computed on the
#' Fisher-z scale and transformed by \eqn{\tanh}). MEM covariates are held at
#' their mean.
#'
#' @param fit An \code{nc_fit} object.
#' @param x Values of the covariate. Default: \code{n} evenly spaced values
#'   between the \code{range} percentiles of the observed covariate, per group.
#' @param group Groups to predict for (default: all).
#' @param n Grid size when \code{x} is not supplied.
#' @param range Percentiles bounding the default grid (manuscript figures use
#'   the 2nd-98th).
#' @param level Confidence level.
#' @return A data frame with columns \code{x}, \code{group}, \code{rho},
#'   \code{lower}, \code{upper}.
#' @export
nc_rho_curve <- function(fit, x = NULL, group = NULL, n = 200L,
                         range = c(0.02, 0.98), level = 0.95) {
  d <- fit$data
  levs <- if (is.null(d$group)) "all" else levels(d$group)
  if (is.null(group)) group <- levs
  q <- stats::qnorm((1 + level) / 2)
  do.call(rbind, lapply(group, function(g) {
    xs <- x
    if (is.null(xs)) {
      xo <- if (is.null(d$group)) d$x else d$x[d$group == g]
      r <- stats::quantile(xo, range)
      xs <- seq(r[1], r[2], length.out = n)
    }
    pr <- .nc_predict_eta(fit, xs, g)
    data.frame(x = xs, group = g, rho = tanh(pr$eta),
               lower = tanh(pr$eta - q * pr$se), upper = tanh(pr$eta + q * pr$se))
  }))
}

.nc_predict_eta <- function(fit, xs, g) {
  d <- fit$data; m <- length(xs)
  nd <- data.frame(x = xs)
  if (!is.null(d$group)) {
    nd$group <- factor(rep(g, m), levels = levels(d$group))
    nd$ogroup <- factor(rep(g, m), levels = levels(d$group), ordered = TRUE)
  }
  if (!is.null(d$mem)) for (cn in colnames(d$mem)) nd[[cn]] <- mean(d$mem[, cn])
  p <- stats::predict(fit$fit, eq = 5, newdata = nd, type = "link", se.fit = TRUE)
  list(eta = as.numeric(p$fit), se = as.numeric(p$se.fit))
}

## Range of the fitted correlation curve over the observed covariate (single
## group), i.e. the manuscript's Delta rho-hat.
.nc_delta_rho <- function(fit) {
  if (!is.null(fit$data$group)) return(NA_real_)
  cr <- tryCatch(nc_rho_curve(fit, range = c(0, 1), n = 400L), error = function(e) NULL)
  if (is.null(cr)) NA_real_ else diff(range(cr$rho))
}

#' Divergence between group-specific correlation curves
#'
#' Predicts each group's curve on a common grid of evenly spaced covariate
#' values spanning the observed range and reports the mean and maximum absolute
#' difference from the reference group (manuscript:
#' \eqn{\overline{|\Delta\hat\rho_{\rm diff}|}} and
#' \eqn{\max|\Delta\hat\rho_{\rm diff}|}, 1,000 grid values).
#'
#' @param fit A grouped \code{nc_fit}.
#' @param n_grid Number of grid values.
#' @return Data frame, one row per non-reference group.
#' @export
nc_group_divergence <- function(fit, n_grid = 1000L) {
  d <- fit$data
  if (is.null(d$group)) stop("fit has no groups")
  xs <- seq(min(d$x), max(d$x), length.out = n_grid)
  levs <- levels(d$group)
  ref <- tanh(.nc_predict_eta(fit, xs, levs[1])$eta)
  do.call(rbind, lapply(levs[-1], function(g) {
    dif <- tanh(.nc_predict_eta(fit, xs, g)$eta) - ref
    data.frame(group = g, reference = levs[1], mean_abs_diff = mean(abs(dif)),
               max_abs_diff = max(abs(dif)))
  }))
}

#' @export
print.nc_fit <- function(x, ...) {
  cat(sprintf("NicheCorr fit: %s - %s, %d cells%s\n",
              x$genes[1], x$genes[2], x$data$n,
              if (is.null(x$data$group)) "" else
                sprintf(", groups: %s", paste(levels(x$data$group), collapse = " / "))))
  cat(sprintf("  converged: %s", x$converged))
  if (!is.null(x$data$mem)) cat(sprintf("; %d MEM covariate(s)", ncol(x$data$mem)))
  cat("\n")
  t <- x$test
  cat(sprintf("  test (%s): statistic = %.3f, df = %s, p = %s\n", t$term, t$statistic,
              if (is.na(t$df)) "-" else format(round(t$df, 2)),
              if (is.na(t$p.value)) "not computed" else format.pval(t$p.value, digits = 3)))
  if (!is.null(x$delta_aic)) cat(sprintf("  delta AIC (null - full) = %.2f\n", x$delta_aic))
  if (!is.na(x$delta_rho)) cat(sprintf("  range of rho(x) = %.3f\n", x$delta_rho))
  invisible(x)
}

#' @export
summary.nc_fit <- function(object, ...) {
  data.frame(gene1 = object$genes[1], gene2 = object$genes[2],
             n = object$data$n, statistic = object$test$statistic, df = object$test$df,
             p.value = object$test$p.value,
             delta_aic = if (is.null(object$delta_aic)) NA_real_ else object$delta_aic,
             delta_rho = object$delta_rho, converged = object$converged)
}

#' @export
predict.nc_fit <- function(object, x = NULL, group = NULL, ...)
  nc_rho_curve(object, x = x, group = group, ...)

#' Fit NicheCorr to many gene pairs
#'
#' Applies \code{\link{nc_fit}} to each pair, optionally in parallel (forked
#' processes; on Windows \code{cores} is set to 1), and adjusts p-values across
#' pairs by the Benjamini-Hochberg procedure. On a cluster, split \code{pairs}
#' into blocks (e.g. one array task per block) and combine the tables with
#' \code{rbind} before calling \code{\link{nc_adjust}}.
#'
#' @param counts Cells x genes matrix of raw counts for the index cells, with
#'   gene names as column names.
#' @param pairs Data frame with columns \code{gene1}, \code{gene2} (names or
#'   column indices). Default: all pairs of columns.
#' @param x,group,mem,... Passed to \code{\link{nc_fit}}.
#' @param cores Number of parallel workers.
#' @param keep_fits Return the fitted objects as attribute \code{fits}.
#' @return Data frame, one row per pair, with test results, \code{p.adjust},
#'   \eqn{\Delta}AIC, the correlation range (single group) or mean/max
#'   divergence between groups, and an \code{error} column.
#' @export
nc_fit_pairs <- function(counts, pairs = NULL, x, group = NULL, mem = NULL, ...,
                         cores = 1L, keep_fits = FALSE) {
  counts <- as.matrix(counts)
  if (is.null(colnames(counts))) colnames(counts) <- paste0("gene", seq_len(ncol(counts)))
  if (is.null(pairs)) {
    cb <- utils::combn(ncol(counts), 2)
    pairs <- data.frame(gene1 = colnames(counts)[cb[1, ]], gene2 = colnames(counts)[cb[2, ]])
  }
  one <- function(p) {
    g1 <- pairs$gene1[p]; g2 <- pairs$gene2[p]
    f <- tryCatch(nc_fit(counts[, g1], counts[, g2], x, group = group, mem = mem,
                         genes = c(as.character(g1), as.character(g2)), ...),
                  error = function(e) conditionMessage(e))
    f
  }
  if (.Platform$OS.type == "windows") cores <- 1L
  fits <- if (cores > 1L) parallel::mclapply(seq_len(nrow(pairs)), one, mc.cores = cores) else
          lapply(seq_len(nrow(pairs)), one)
  rows <- lapply(seq_along(fits), function(p) {
    f <- fits[[p]]
    if (is.character(f))
      return(data.frame(gene1 = pairs$gene1[p], gene2 = pairs$gene2[p],
                        n = NA, statistic = NA, df = NA, p.value = NA, delta_aic = NA,
                        delta_rho = NA, converged = FALSE, error = f))
    s <- summary(f); s$error <- NA_character_
    if (!is.null(f$data$group)) {
      dv <- tryCatch(nc_group_divergence(f), error = function(e) NULL)
      if (!is.null(dv)) { s$mean_abs_diff <- max(dv$mean_abs_diff); s$max_abs_diff <- max(dv$max_abs_diff) }
    }
    s
  })
  allcols <- unique(unlist(lapply(rows, names)))
  rows <- lapply(rows, function(r) { r[setdiff(allcols, names(r))] <- NA; r[allcols] })
  out <- nc_adjust(do.call(rbind, rows))
  if (keep_fits) attr(out, "fits") <- fits
  out
}

#' Benjamini-Hochberg adjustment across gene pairs
#'
#' @param results A results table with a \code{p.value} column (from
#'   \code{\link{nc_fit_pairs}}, possibly combined from several jobs).
#' @return The table with column \code{p.adjust}, ordered by it.
#' @export
nc_adjust <- function(results) {
  results$p.adjust <- stats::p.adjust(results$p.value, method = "BH")
  results[order(results$p.adjust, -results$statistic), , drop = FALSE]
}
