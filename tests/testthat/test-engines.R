test_that("rectangle probabilities are correct", {
  a <- c(-1, -Inf, 0.2); b <- c(0.5, 0.3, Inf); c <- c(-0.3, -2, -Inf); d <- c(1, 0, 0.4)
  lp1 <- log(pnorm(b) - pnorm(a)); lp2 <- log(pnorm(d) - pnorm(c))
  r <- c(0.6, -0.4, 0.8)
  got <- exp(NicheCorr:::.ncj_rectangles_cpp(a, b, c, d, lp1, lp2, r)$logpmf)
  ref <- sapply(1:3, function(i) integrate(function(z) dnorm(z) *
           (pnorm((d[i] - r[i] * z) / sqrt(1 - r[i]^2)) - pnorm((c[i] - r[i] * z) / sqrt(1 - r[i]^2))),
           a[i], b[i], rel.tol = 1e-10)$value)
  expect_equal(got, ref, tolerance = 1e-7)
  z <- NicheCorr:::.ncj_rectangles_cpp(a, b, c, d, lp1, lp2, c(0, 0, 0))$logpmf
  expect_equal(z, lp1 + lp2)
})

test_that("compiled and R screen statistics agree", {
  sg <- nc_simulate_genes(n = 400, n_genes = 6, n_signal = 1, seed = 2)
  st <- NicheCorr:::ncj_setup(sg$x, k = 6)
  pp <- data.frame(i = c(1, 2, 3), j = c(4, 5, 6))
  res <- NicheCorr:::ncj_screen(sg$counts, pp, st)
  R <- attr(res, "R"); V <- attr(res, "V")
  b <- NicheCorr:::ncj_screen_basis(st)
  a1 <- NicheCorr:::ncj_screen_stat(R, V, pp, b, use_cpp = TRUE)
  a2 <- NicheCorr:::ncj_screen_stat(R, V, pp, b, use_cpp = FALSE)
  expect_equal(a1$statistic, a2$statistic, tolerance = 1e-8)
  expect_equal(a1$rho0, a2$rho0, tolerance = 1e-10)
})

test_that("screen separates signal from null pairs", {
  sg <- nc_simulate_genes(n = 1500, n_genes = 10, n_signal = 2, shape = "sine", amp = 0.6,
                          mean = "constant", seed = 7)
  scr <- nc_screen(sg$counts, sg$x)
  m <- merge(scr, sg$truth)
  expect_true(all(m$p.adjust[m$signal] < 0.01))
  expect_true(all(c("amplitude", "edf") %in% names(scr)))
})

test_that("binned permutation test returns a valid p-value", {
  s <- nc_simulate_pair(800, lambda = 0, seed = 1)
  r <- nc_binned_perm_test(s$y1, s$y2, s$x, L = 10, B = 49, seed = 1)
  expect_true(r$p.value > 0 && r$p.value <= 1)
})

test_that("native engine recovers a correlation curve", {
  skip_on_cran()
  s <- nc_simulate_pair(x = seq(0, 1, length.out = 600), shape = "linear", amp = 0.6,
                        mean = "constant", mu_constant = 8, phi = c(0.3, 0.3), seed = 11)
  f <- nc_fit(s$y1, s$y2, s$x, engine = "native")
  cr <- nc_rho_curve(f, x = c(0.1, 0.5, 0.9))
  expect_equal(cr$rho, 0.6 * (2 * c(0.1, 0.5, 0.9) - 1), tolerance = 0.2)
  expect_gt(f$loglik_ratio, 10)
})

test_that("GJRM engine fits single and grouped models", {
  skip_if_not_installed("GJRM")
  skip_on_cran()
  set.seed(4)
  x <- seq(0, 1, length.out = 800)
  g <- factor(rep(c("ref", "alt"), 400), levels = c("ref", "alt"))
  s <- nc_simulate_pair(x = x, shape = function(z) ifelse(g == "alt", 0.6 * (2 * z - 1), 0),
                        mean = "constant", mu_constant = 8, phi = c(0.3, 0.3))
  f <- nc_fit(s$y1, s$y2, x, group = g, engine = "gjrm")
  expect_s3_class(f, "nc_fit")
  expect_lt(f$test$p.value, 0.01)
  dv <- nc_group_divergence(f)
  expect_gt(dv$max_abs_diff, 0.5)
})
