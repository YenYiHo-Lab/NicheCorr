## =============================================================================
##  Co-expression networks, gene-level statistics and ligand-receptor analysis.
## =============================================================================

.sig_pairs <- function(results, alpha, p_col) {
  if (!all(c("gene1", "gene2", "statistic", p_col) %in% names(results)))
    stop("results need columns gene1, gene2, statistic and ", p_col)
  results[!is.na(results[[p_col]]) & results[[p_col]] < alpha, , drop = FALSE]
}

#' Gene-level statistics from significant pairs
#'
#' Sums the pair-level chi-square statistics over the significant pairs each
#' gene belongs to, \eqn{A_g = \sum_{\{g,g'\}\in\mathcal P}\chi^2(g,g')}, so
#' genes in more (and stronger) niche-dependent pairs score higher. These are
#' the inputs to \code{\link{nc_ligand_activity}} and \code{\link{nc_niche_lr}}.
#'
#' @param results Output of \code{\link{nc_fit_pairs}} (or any table with
#'   \code{gene1}, \code{gene2}, \code{statistic} and a p-value column).
#' @param alpha Significance threshold.
#' @param p_col Column holding the (adjusted) p-values.
#' @return Named numeric vector, decreasing.
#' @export
nc_gene_stats <- function(results, alpha = 0.05, p_col = "p.adjust") {
  s <- .sig_pairs(results, alpha, p_col)
  v <- tapply(c(s$statistic, s$statistic), c(as.character(s$gene1), as.character(s$gene2)), sum)
  sort(v, decreasing = TRUE)
}

#' Niche-dependent co-expression network
#'
#' @inheritParams nc_gene_stats
#' @return An \code{igraph} graph if igraph is installed (edge attribute
#'   \code{weight} = \eqn{\log_{10}\chi^2}, vertex attribute \code{degree}),
#'   otherwise an edge data frame.
#' @export
nc_network <- function(results, alpha = 0.05, p_col = "p.adjust") {
  s <- .sig_pairs(results, alpha, p_col)
  edges <- data.frame(from = s$gene1, to = s$gene2, statistic = s$statistic,
                      weight = log10(1 + pmax(s$statistic, 0)))
  if (!requireNamespace("igraph", quietly = TRUE)) return(edges)
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  igraph::V(g)$degree <- igraph::degree(g)
  g
}

.as_gene_stats <- function(gene_stats) {
  if (is.data.frame(gene_stats)) {
    nm <- intersect(c("total_stat", "stat", "A"), names(gene_stats))[1]
    gene_stats <- stats::setNames(gene_stats[[nm]], gene_stats$gene)
  }
  if (is.null(names(gene_stats))) stop("gene_stats must be named by gene")
  gene_stats
}

#' Ligand activity from NicheCorr gene statistics
#'
#' Scores each candidate ligand by how strongly its predicted downstream
#' targets carry niche-dependent co-expression signal. For ligand \eqn{l}, the
#' target-regulatory potentials in \code{ligand_target_matrix} (e.g. NicheNet)
#' are standardized over the measured genes, the top \code{K} targets are kept
#' with weights \eqn{w_j} proportional to their potential (mean 1), and
#' \deqn{S_l = \frac{\sum_{j \in \mathrm{top}K} A_j w_j}{\sqrt{\sum_j w_j^2}},}
#' with \eqn{A_j} the gene-level statistic (\code{\link{nc_gene_stats}};
#' genes not in any significant pair score 0). This is the ligand-scoring
#' step of Niche-LR with NicheCorr statistics in place of Niche-DE
#' \eqn{t}-statistics.
#'
#' @param gene_stats Named vector from \code{\link{nc_gene_stats}}, or a data
#'   frame with columns \code{gene} and \code{total_stat}.
#' @param ligand_target_matrix Targets (rows) x ligands (columns) matrix of
#'   regulatory potentials.
#' @param genes All genes measured (targets are restricted to these).
#' @param ligands Candidate ligands (default: all columns).
#' @param K Number of top targets per ligand.
#' @param truncation_value Gene statistics are truncated at this value.
#' @return Data frame of ligands with \code{score} and the five
#'   \code{top_genes} contributing most, ordered by score.
#' @export
nc_ligand_activity <- function(gene_stats, ligand_target_matrix, genes,
                               ligands = NULL, K = 5L, truncation_value = Inf) {
  gs <- .as_gene_stats(gene_stats)
  if (is.null(ligands)) ligands <- colnames(ligand_target_matrix)
  ligands <- intersect(ligands, colnames(ligand_target_matrix))
  tg <- intersect(genes, rownames(ligand_target_matrix))
  if (length(tg) < K) stop("Fewer than K measured genes are in the ligand-target matrix")
  sig <- stats::setNames(rep(0, length(tg)), tg)
  hit <- intersect(names(gs), tg)
  sig[hit] <- pmin(gs[hit], abs(truncation_value))
  ltm <- ligand_target_matrix[tg, ligands, drop = FALSE]
  res <- lapply(ligands, function(l) {
    v <- as.numeric(scale(ltm[, l]))
    if (all(!is.finite(v))) return(NULL)
    top <- order(v, decreasing = TRUE)[seq_len(K)]
    w <- v[top] / mean(v[top])
    contrib <- sig[top] * w
    data.frame(ligand = l, score = sum(contrib) / sqrt(sum(w^2)),
               top_genes = paste(tg[top][order(contrib, decreasing = TRUE)][1:min(5, K)],
                                 collapse = ","))
  })
  out <- do.call(rbind, res)
  out[order(out$score, decreasing = TRUE), , drop = FALSE]
}

#' Niche-LR with NicheCorr gene statistics
#'
#' Ligand-receptor prioritization between a ligand-expressing niche cell type
#' and a receptor-expressing index cell type, following Niche-LR (Niche-DE
#' package, Mason et al.) but scoring ligands with NicheCorr gene-level
#' statistics. Requires a Niche-DE object on which \code{niche_DE()} has been
#' run (used for kernel choice per ligand, reference expression and the
#' ligand/receptor expression filters).
#'
#' Adapted from the Niche-DE function \code{niche_LR_cell()}; the ligand
#' score replaces the Niche-DE \eqn{t}-statistics by \code{gene_stats} for
#' every kernel bandwidth.
#'
#' @param object A Niche-DE object.
#' @param ligand_cell,receptor_cell Cell-type names as in the object.
#' @param ligand_target_matrix Targets x ligands matrix (e.g. NicheNet).
#' @param lr_mat Two-column ligand-receptor table.
#' @param gene_stats Output of \code{\link{nc_gene_stats}}.
#' @param K Top targets per ligand.
#' @param M Maximum number of ligands passing the activity filter.
#' @param alpha FDR level for ligand and receptor expression tests.
#' @param alpha_2 Quantile of reference expression used as the expression
#'   baseline.
#' @param truncation_value Truncation of gene statistics.
#' @return Data frame of ligand, receptor and the top downstream genes.
#' @export
nc_niche_lr <- function(object, ligand_cell, receptor_cell, ligand_target_matrix,
                        lr_mat, gene_stats, K = 5L, M = 15L, alpha = 0.05,
                        alpha_2 = 0.01, truncation_value = 2000) {
  gs <- .as_gene_stats(gene_stats)
  niche <- which(colnames(object@num_cells) == ligand_cell)
  index <- which(colnames(object@num_cells) == receptor_cell)
  if (!length(niche) || !length(index)) stop("Unknown ligand_cell or receptor_cell")
  n_sigma <- length(object@sigma)
  log_liks <- sapply(object@niche_DE, function(res)
    unlist(lapply(res, function(r) r$log_likelihood)))
  top_kernel <- if (n_sigma >= 2L) apply(as.matrix(log_liks), 1, which.max) else
                rep(1L, length(object@gene_names))
  sig_all <- stats::setNames(rep(NA_real_, length(object@gene_names)), object@gene_names)
  hit <- intersect(names(gs), object@gene_names)
  sig_all[hit] <- pmax(pmin(gs[hit], abs(truncation_value)), -abs(truncation_value))
  L <- object@ref_expr
  CT_filter <- apply(L, 1, function(x) stats::quantile(x, 0.25))
  cand_lig <- colnames(L)[which(L[niche, ] > CT_filter[niche])]
  ltm <- ligand_target_matrix[, colnames(ligand_target_matrix) %in% cand_lig, drop = FALSE]
  score <- rep(NA_real_, ncol(ltm)); top_DE <- vector("list", ncol(ltm))
  names(top_DE) <- colnames(ltm)
  for (j in seq_len(ncol(ltm))) {
    genes <- names(sig_all)[!is.na(sig_all)]
    genes <- genes[genes %in% rownames(ltm)]
    if (length(genes) < K) next
    v <- as.numeric(scale(ltm[genes, j]))
    top <- order(v, decreasing = TRUE)[seq_len(K)]
    w <- v[top] / mean(v[top])
    s <- sig_all[genes][top]
    score[j] <- sum(s * w) / sqrt(sum(w^2))
    top_DE[[j]] <- paste(genes[top][order(s * w, decreasing = TRUE)][1:min(5, K)], collapse = ",")
  }
  keep <- which(score >= max(1.64, sort(score, decreasing = TRUE)[min(M, sum(!is.na(score)))]))
  top_lig <- colnames(ltm)[keep]
  ## Expression of `gene` in cells of type `cell` among cells with a nonzero
  ## niche; kernel and cell-type filter follow `ligand` (as in Niche-LR).
  expr_test <- function(gene, cell, kernel_ct, ligand = gene) {
    ig <- which(colnames(L) == gene); il <- which(colnames(L) == ligand)
    if (!length(ig) || !length(il)) return(NA_real_)
    tk <- top_kernel[il]
    en <- object@effective_niche[[tk]][, kernel_ct]
    keep_c <- which(en > min(en))
    Y <- object@counts[keep_c, ig]
    nst <- ifelse(object@num_cells[keep_c, , drop = FALSE] > 0, 1, 0)
    nst[, which(L[, il] < CT_filter)] <- 0
    m <- sum(nst[, cell] == 1)
    lam <- mean(Y[nst[, cell] == 1])
    base <- stats::quantile(L[cell, ], alpha_2)
    1 - stats::pnorm((lam - base) / sqrt(lam / m))
  }
  lp <- stats::p.adjust(vapply(top_lig, expr_test, numeric(1), cell = niche,
                               kernel_ct = index), "BH")
  ligands <- top_lig[which(lp < alpha)]
  lr <- lr_mat[lr_mat[, 1] %in% ligands & lr_mat[, 2] %in% colnames(L), , drop = FALSE]
  if (!nrow(lr)) stop("No ligand-receptor pairs pass the ligand filters")
  rp <- stats::p.adjust(vapply(seq_len(nrow(lr)), function(r)
    expr_test(lr[r, 2], index, niche, ligand = lr[r, 1]), numeric(1)), "BH")
  out <- data.frame(ligand = lr[, 1], receptor = lr[, 2], receptor_padj = rp)
  out <- out[which(out$receptor_padj < alpha), , drop = FALSE]
  if (!nrow(out)) stop("No ligand-receptor pairs pass the receptor filter")
  out$top_downstream_genes <- unlist(top_DE[out$ligand])
  rownames(out) <- NULL
  out
}
