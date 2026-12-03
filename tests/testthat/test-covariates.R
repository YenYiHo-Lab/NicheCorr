test_that("effective niche matches a direct computation", {
  set.seed(1)
  xy <- matrix(runif(60), 30); ty <- sample(c("a", "b"), 30, TRUE)
  E <- nc_effective_niche(xy, ty, sigma = 0.3, standardize = FALSE)
  D2 <- as.matrix(dist(xy))^2; K <- exp(-D2 / 0.3^2); diag(K) <- 0
  expect_equal(unname(E[, "a"]), unname(drop(K %*% (ty == "a"))))
  Es <- nc_effective_niche(xy, ty, sigma = 0.3)
  expect_equal(unname(colMeans(Es)), c(0, 0), tolerance = 1e-12)
  expect_equal(unname(apply(Es, 2, sd)), c(1, 1), tolerance = 1e-12)
})

test_that("index subsets keep all cells as neighbours", {
  set.seed(2)
  xy <- matrix(runif(80), 40); ty <- sample(c("a", "b"), 40, TRUE)
  full <- nc_effective_niche(xy, ty, 0.2, standardize = FALSE)
  sub <- nc_effective_niche(xy, ty, 0.2, index = ty == "a", standardize = FALSE)
  expect_equal(unname(sub[, 1:2]), unname(full[ty == "a", ]), ignore_attr = TRUE)
})

test_that("third-gene covariate is a normalized kernel average", {
  set.seed(3)
  xy <- matrix(runif(60), 30); ty <- sample(c("t", "f"), 30, TRUE)
  ex <- matrix(rpois(30, 3), 30, dimnames = list(NULL, "G"))
  Y <- nc_thirdgene(xy, ty, ex, "f", sigma = 0.4)
  K <- exp(-as.matrix(dist(xy))^2 / 0.4^2)[, ty == "f"]
  expect_equal(unname(Y[, 1]), unname(drop(K %*% ex[ty == "f", 1]) / rowSums(K)))
})

test_that("bandwidth selection returns a candidate", {
  sim <- nc_simulate_tissue(300, seed = 1)
  bw <- nc_select_bandwidth(sim$cells[, 1:2], sim$cells$cell_type, c(0.5, 1, 2, 4))
  expect_true(bw$sigma %in% c(0.5, 1, 2, 4))
  expect_equal(bw$table$cosine_distance[4], 0)
})

test_that("MEMs are centred, orthogonal and ordered", {
  sim <- nc_simulate_tissue(200, seed = 5)
  M <- nc_mem(sim$cells[, 1:2], k = 6, n_mem = 8)
  expect_equal(unname(colMeans(M)), rep(0, ncol(M)), tolerance = 1e-8)
  G <- crossprod(M) / nrow(M)
  expect_equal(unname(G), diag(ncol(M)), tolerance = 1e-8)
  expect_false(is.unsorted(rev(attr(M, "eigenvalues"))))
})
