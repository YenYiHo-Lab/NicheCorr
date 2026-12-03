## =============================================================================
##  ncj_screen.R
##  Closed-form score test for niche-varying dependence under the NB-marginal
##  Gaussian-copula model. Uses engine_native.R (ncj_setup, ncj_margin,
##  ncj_marginal_start, ncj_model, ncj_lambdas, ncj_penalty, ncj_counts,
##  ncj_offsets, ncj_control). Internal; user entry point is nc_screen().
##
##  Hypothesis: H0 rho(x) is constant across the niche (any constant, not only 0)
##              versus rho(x) varying along the setup's spline basis.
##
##  Method
##  ------
##  1. Per GENE (once, reused by every pair the gene appears in): penalized NB
##     fit of the marginal mean on the setup's intercept + niche spline, with an
##     optional log-exposure offset.
##  2. Per cell, the discrete-margin normal score
##         r = E[Z | a < Z <= b] = (phi(a) - phi(b)) / P(Y = y),
##     where a, b are the normal quantiles of the fitted NB CDF at y - 1 and y,
##     and its expected square v = E[r^2] under the fitted margin, which measures
##     how much latent information survives discretisation (v <= 1).
##  3. Per PAIR, u = r1 r2 and w = v1 v2. Under the Gaussian copula, to first
##     order in rho, E[u | x] = rho(x) w(x). With rho0_hat = sum(u) / sum(w), the
##     score in the spline directions is S = B'(u - rho0_hat w), and
##         T = S' V^{-1} S  ~  chi^2 with (k - 1) df under H0,
##     with V a sandwich (robust) variance. A model-based variance is also
##     returned for reference; do not use it for inference (see below).
##
##  Every per-pair quantity is a sum over cells against the shared basis and is
##  computed in one pass over cells by the compiled kernel in src/screen.cpp.
##
##  Validated by simulation (see validate_ncj_screen.R). Known limits:
##   - First order in rho. Conservative when |rho0| is large (Type I at 0.05 was
##     0.017 at rho0 = 0.7), and rho0_hat is slightly biased there.
##   - Two-stage: margins are estimated once and treated as fixed.
##   - Cells are assumed independent. No MEM covariates, single group only.
##   - It is a test plus a first-order rho0. Report fitted curves from the joint
##     model (ncj_fit), not from this screen.
## =============================================================================

## Basis for the dependence alternative: the setup's centred niche spline.
ncj_screen_basis <- function(setup) {
  if (length(setup$levels) > 1L) stop("ncj_screen supports a single group only")
  if (ncol(setup$mem)) stop("ncj_screen supports setups without MEM covariates only")
  Bc <- setup$design$X[, setup$design$role == "smooth", drop = FALSE]
  kk <- ncol(Bc)
  ## n x kk^2 matrix of basis cross-products, built once per section
  BB <- Bc[, rep(seq_len(kk), times = kk), drop = FALSE] *
        Bc[, rep(seq_len(kk), each = kk), drop = FALSE]
  list(Bc = Bc, BB = BB, kk = kk)
}

## E[r^2] under NB(mu, size), on a grid of log-mu values, interpolated to cells.
ncj_screen_info <- function(eta, logsize, grid = 48L, ymax_cap = 2e5) {
  lg <- seq(min(eta) - 0.01, max(eta) + 0.01, length.out = grid)
  size <- exp(logsize)
  vals <- vapply(lg, function(e) {
    top <- stats::qnbinom(1e-12, size = size, mu = exp(e), lower.tail = FALSE) + 2
    yy <- seq.int(0, min(top, ymax_cap))
    mm <- ncj_margin(yy, rep(e, length(yy)), logsize)
    ok <- is.finite(mm$lp) & mm$lp > -700
    d <- exp(stats::dnorm(mm$a[ok], log = TRUE) - mm$lp[ok] / 2) -
         exp(stats::dnorm(mm$b[ok], log = TRUE) - mm$lp[ok] / 2)
    sum(d * d)
  }, numeric(1))
  stats::approx(lg, vals, xout = eta, rule = 2)$y
}

## Per-gene stage: marginal NB fit, residuals r and information v.
ncj_screen_gene <- function(y, setup, lambda = 1, offset = NULL,
                            control = ncj_control()) {
  n <- setup$n
  y <- ncj_counts(y, n)
  offset <- ncj_offsets(offset, n)
  if (sum(y) == 0) stop("all-zero gene")
  X <- setup$design$X
  model <- ncj_model(setup, "full")
  Pm <- ncj_penalty(model, ncj_lambdas(lambda, setup))[model$index$mu1, model$index$mu1,
                                                         drop = FALSE]
  par <- ncj_marginal_start(y, X, Pm, offset, control)
  p <- ncol(X)
  eta <- drop(X %*% par[seq_len(p)]) + offset
  logsize <- par[p + 1L]
  m <- ncj_margin(y, eta, logsize)
  r <- exp(stats::dnorm(m$a, log = TRUE) - m$lp) - exp(stats::dnorm(m$b, log = TRUE) - m$lp)
  list(r = r, v = ncj_screen_info(eta, logsize), eta = eta, logsize = logsize)
}

## Per-pair stage for a block of pairs. R, V: n x G matrices from ncj_screen_gene.
ncj_screen_stat <- function(R, V, pairs, basis, use_cpp = TRUE) {
  if (use_cpp) {
    o <- .ncj_screen_pairs_cpp(R, V, as.integer(pairs$i) - 1L, as.integer(pairs$j) - 1L,
                              t(basis$Bc))
    kk <- basis$kk
    return(data.frame(i = pairs$i, j = pairs$j, rho0 = o$rho0, statistic = o$robust,
                      df = kk,
                      p.value = stats::pchisq(o$robust, kk, lower.tail = FALSE),
                      p.value_model = stats::pchisq(o$model, kk, lower.tail = FALSE)))
  }
  U <- R[, pairs$i, drop = FALSE] * R[, pairs$j, drop = FALSE]
  W <- V[, pairs$i, drop = FALSE] * V[, pairs$j, drop = FALSE]
  sw <- colSums(W)
  rho0 <- colSums(U) / sw
  E <- U - sweep(W, 2L, rho0, "*")
  E2 <- E * E
  Bc <- basis$Bc; kk <- basis$kk
  S   <- crossprod(Bc, E)            # kk   x P  scores
  BW  <- crossprod(Bc, W)            # kk   x P
  BE  <- crossprod(Bc, E2)           # kk   x P
  BBW <- crossprod(basis$BB, W)      # kk^2 x P
  BBE <- crossprod(basis$BB, E2)     # kk^2 x P
  se2 <- colSums(E2)
  P <- ncol(U)
  stat <- stat_model <- rep(NA_real_, P)
  for (q in seq_len(P)) {
    m <- BW[, q] / sw[q]
    Imod <- matrix(BBW[, q], kk, kk) - tcrossprod(BW[, q]) / sw[q]
    Irob <- matrix(BBE[, q], kk, kk) - tcrossprod(m, BE[, q]) -
            tcrossprod(BE[, q], m) + se2[q] * tcrossprod(m)
    s <- S[, q]
    stat[q] <- tryCatch(sum(s * solve(Irob, s)), error = function(e) NA_real_)
    stat_model[q] <- tryCatch(sum(s * solve(Imod, s)), error = function(e) NA_real_)
  }
  data.frame(i = pairs$i, j = pairs$j, rho0 = rho0, statistic = stat, df = kk,
             p.value = stats::pchisq(stat, kk, lower.tail = FALSE),
             p.value_model = stats::pchisq(stat_model, kk, lower.tail = FALSE))
}

## Full screen: counts n x G (RAW integers), pairs data.frame(i, j) of columns.
ncj_screen <- function(counts, pairs, setup, lambda = 1, offset = NULL,
                       control = ncj_control(), block = 5000L, verbose = FALSE) {
  counts <- as.matrix(counts)
  if (nrow(counts) != setup$n) stop("counts must have one row per cell in setup")
  if (!is.data.frame(pairs) || !all(c("i", "j") %in% names(pairs)) || !nrow(pairs))
    stop("pairs must be a data.frame with columns i and j")
  basis <- ncj_screen_basis(setup)
  genes <- sort(unique(c(pairs$i, pairs$j)))
  R <- V <- matrix(NA_real_, setup$n, ncol(counts))
  gene_status <- stats::setNames(rep("ok", length(genes)), genes)
  for (g in genes) {
    fit <- tryCatch(ncj_screen_gene(counts[, g], setup, lambda, offset, control),
                    error = function(e) conditionMessage(e))
    if (is.character(fit)) { gene_status[as.character(g)] <- fit; next }
    R[, g] <- fit$r; V[, g] <- fit$v
    if (verbose) cat(".")
  }
  if (verbose) cat("\n")
  bad_gene <- genes[gene_status != "ok"]
  usable <- !(pairs$i %in% bad_gene | pairs$j %in% bad_gene)
  out <- data.frame(i = pairs$i, j = pairs$j, rho0 = NA_real_, statistic = NA_real_,
                    df = basis$kk, p.value = NA_real_, p.value_model = NA_real_,
                    status = ifelse(usable, "ok", "gene fit failed"))
  idx <- which(usable)
  if (length(idx)) {
    for (blk in split(idx, ceiling(seq_along(idx) / block))) {
      res <- ncj_screen_stat(R, V, pairs[blk, , drop = FALSE], basis)
      out[blk, c("rho0", "statistic", "p.value", "p.value_model")] <-
        res[, c("rho0", "statistic", "p.value", "p.value_model")]
    }
  }
  out$status[out$status == "ok" & is.na(out$p.value)] <- "singular variance"
  out$p.adjust <- stats::p.adjust(ifelse(is.na(out$p.value), 1, out$p.value), "BH")
  attr(out, "gene_status") <- gene_status
  attr(out, "R") <- R
  attr(out, "V") <- V
  out
}

## =============================================================================
##  First-order rho(x) curves by Demmler-Reinsch, one per pair
## =============================================================================
##  The screen's working model E[u | x] = w(x) rho(x), with u = r1 r2 and
##  w = v1 v2, is linear in rho(x). Writing rho(x) = X(x) beta (intercept plus
##  the setup's niche spline) and weighting by 1/Var(u) ~ 1/w gives a penalized
##  weighted least-squares problem
##      minimise  sum_i (u_i - w_i rho_i)^2 / w_i  +  lambda beta' S beta.
##  Per pair, X'WX = LL' and L^-1 S L^-T = U D U' (Demmler-Reinsch). With
##  z = U' L^-1 X'u, the fit at any lambda is theta_j = z_j / (1 + lambda d_j),
##  so GCV over the whole lambda grid costs O(k) per lambda. The rotation is
##  per pair because the weights w differ by pair; at k <= 10 it costs
##  microseconds. Compiled in src/screen.cpp.
##
##  This is a FIRST-ORDER estimate of rho(x): accurate for moderate |rho|,
##  slightly biased at high |rho| (see the Mehler expansion). Report curves for
##  significant pairs from the joint fit (ncj_fit).

ncj_screen_curve_design <- function(setup) {
  if (length(setup$levels) > 1L || ncol(setup$mem))
    stop("ncj_screen_curve supports a single group without MEM covariates only")
  keep <- setup$design$role %in% c("intercept", "smooth")
  X <- setup$design$X[, keep, drop = FALSE]
  Sfull <- matrix(0, ncol(X), ncol(X))
  sm <- which(setup$design$role[keep] == "smooth")
  Sfull[sm, sm] <- setup$S
  list(X = X, S = Sfull, keep = keep)
}

ncj_screen_curve <- function(R, V, pairs, setup, loglam = seq(-8, 16, length.out = 80)) {
  des <- ncj_screen_curve_design(setup)
  o <- .ncj_dr_curve_cpp(R, V, as.integer(pairs$i) - 1L, as.integer(pairs$j) - 1L,
                        t(des$X), des$S, loglam)
  structure(list(beta = o$beta, loglam = o$loglam, edf = o$edf, n_eff = o$n_eff,
                 pairs = pairs, at_grid_edge = o$loglam %in% range(loglam)),
            class = "ncj_screen_curve")
}

## rho(x) for every pair at new niche values x: a length(x) x P matrix,
## clipped to (-0.999, 0.999).
ncj_screen_curve_predict <- function(fit, setup, x) {
  Xn <- ncj_new_design(setup, x)[, ncj_screen_curve_design(setup)$keep, drop = FALSE]
  pmin(pmax(Xn %*% fit$beta, -0.999), 0.999)
}
