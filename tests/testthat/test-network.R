test_that("gene statistics sum over significant pairs", {
  res <- data.frame(gene1 = c("A", "A", "B"), gene2 = c("B", "C", "C"),
                    statistic = c(10, 5, 2), p.adjust = c(0.01, 0.02, 0.5))
  gs <- nc_gene_stats(res)
  expect_equal(gs[["A"]], 15); expect_equal(gs[["B"]], 10); expect_equal(gs[["C"]], 5)
  ltm <- cbind(L1 = c(A = 1, B = 0.5, C = 0, D = 0.1), L2 = c(0, 0, 1, 0.9))
  la <- nc_ligand_activity(gs, ltm, genes = c("A", "B", "C", "D"), K = 2)
  expect_equal(la$ligand[1], "L1")
})
