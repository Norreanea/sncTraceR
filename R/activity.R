#' Compute a weighted mean expression score per cell or sample.
#' @param expr_mat Gene-by-cell/sample expression matrix.
#' @param genes Genes to score.
#' @param weights Optional named gene weights.
#' @return A numeric vector named by expression columns.
#' @export
weighted_mean_expr <- function(expr_mat, genes, weights = NULL) {
  if (is.null(rownames(expr_mat))) stop("expr_mat must have row names.")
  genes <- intersect(unique(as.character(genes)), rownames(expr_mat))
  if (!length(genes)) return(setNames(rep(NA_real_, ncol(expr_mat)), colnames(expr_mat)))
  sub <- expr_mat[genes, , drop = FALSE]
  if (is.null(weights)) return(Matrix::colMeans(sub))
  w <- as.numeric(weights[match(genes, names(weights))])
  w[!is.finite(w)] <- 0
  if (sum(w) <= 0) return(Matrix::colMeans(sub))
  setNames(as.numeric(Matrix::t(sub) %*% (w / sum(w))), colnames(expr_mat))
}

#' Create expression-matched gene bins for control sampling.
#' @param expr_mat Gene-by-cell/sample expression matrix.
#' @param n_bins Number of quantile bins.
#' @return A list containing bins, genes by bin, and breakpoints.
#' @export
make_expression_bins <- function(expr_mat, n_bins = 24L) {
  if (is.null(rownames(expr_mat))) stop("expr_mat must have row names.")
  means <- Matrix::rowMeans(expr_mat)
  means <- means[is.finite(means)]
  if (length(means) < 5L) stop("Too few finite genes for expression binning.")
  breaks <- unique(stats::quantile(means, probs = seq(0, 1, length.out = n_bins + 1L), na.rm = TRUE))
  if (length(breaks) == 1L) {
    bin <- setNames(rep(1L, length(means)), names(means))
    return(list(gene_bin = bin, genes_by_bin = split(names(bin), bin), breaks = breaks))
  }
  bin <- cut(means, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  names(bin) <- names(means)
  bin <- bin[!is.na(bin)]
  list(gene_bin = bin, genes_by_bin = split(names(bin), bin), breaks = breaks)
}

#' Sample expression-matched control genes.
#' @param target_genes Target gene identifiers.
#' @param bins Output from [make_expression_bins()].
#' @param ctrl_per_target Controls sampled per target.
#' @param seed Reproducibility seed.
#' @return A character vector of control genes.
#' @export
pick_matched_controls <- function(target_genes, bins, ctrl_per_target = 20L, seed = 1L) {
  if (!is.list(bins) || is.null(bins$gene_bin) || is.null(bins$genes_by_bin)) {
    stop("bins must be returned by make_expression_bins().")
  }
  targets <- intersect(unique(as.character(target_genes)), names(bins$gene_bin))
  if (!length(targets)) return(character())
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  controls <- unlist(lapply(targets, function(g) {
    pool <- setdiff(bins$genes_by_bin[[as.character(bins$gene_bin[[g]])]], targets)
    if (!length(pool)) return(character())
    sample(pool, min(length(pool), as.integer(ctrl_per_target)), replace = FALSE)
  }), use.names = FALSE)
  unique(controls)
}

#' Score repression or activation activity from a target gene set.
#' @param expr_mat Gene-by-cell/sample expression matrix.
#' @param target_table Data frame with `gene` and `weight` columns.
#' @param ctrl_per_target Number of matched controls per target.
#' @param min_targets Minimum expressed targets and controls.
#' @param n_bins Number of expression bins.
#' @param seed Reproducibility seed.
#' @param direction `repression` returns negative target-minus-control scores.
#' @return A named activity vector.
#' @export
score_srna_activity <- function(expr_mat, target_table, ctrl_per_target = 20L,
                                min_targets = 15L, n_bins = 24L, seed = 1L,
                                direction = c("repression", "activation")) {
  direction <- match.arg(direction)
  if (is.null(rownames(expr_mat)) || anyDuplicated(rownames(expr_mat))) {
    stop("Expression rows must have unique gene identifiers.")
  }
  if (!all(c("gene", "weight") %in% names(target_table))) {
    stop("target_table must contain gene and weight columns.")
  }
  targets <- unique(target_table$gene[target_table$weight > 0])
  if (length(intersect(targets, rownames(expr_mat))) < min_targets) {
    return(setNames(rep(NA_real_, ncol(expr_mat)), colnames(expr_mat)))
  }
  bins <- make_expression_bins(expr_mat, n_bins = n_bins)
  controls <- pick_matched_controls(targets, bins, ctrl_per_target, seed)
  if (length(intersect(controls, rownames(expr_mat))) < min_targets) {
    return(setNames(rep(NA_real_, ncol(expr_mat)), colnames(expr_mat)))
  }
  weights <- as.numeric(target_table$weight[match(targets, target_table$gene)])
  names(weights) <- targets
  target_score <- weighted_mean_expr(expr_mat, targets, weights)
  control_score <- weighted_mean_expr(expr_mat, controls)
  delta <- target_score - control_score
  if (direction == "repression") delta <- -delta
  names(delta) <- colnames(expr_mat)
  delta
}

#' Permute group labels and test a mean difference.
#' @param x Numeric values.
#' @param group Group labels.
#' @param group1 Group defining the numerator of the contrast.
#' @param group0 Reference group.
#' @param nperm Number of permutations.
#' @param seed Reproducibility seed.
#' @param alternative Alternative hypothesis.
#' @return A list containing p-value, observed difference, and group sizes.
#' @export
perm_test_delta_mean <- function(x, group, group1, group0, nperm = 2000L,
                                 seed = 1L, alternative = c("two.sided", "greater", "less")) {
  alternative <- match.arg(alternative)
  ok <- is.finite(x) & !is.na(group)
  x <- as.numeric(x[ok]); group <- as.character(group[ok])
  if (!all(c(as.character(group1), as.character(group0)) %in% group)) {
    return(list(p = NA_real_, obs = NA_real_, n_group1 = 0L, n_group0 = 0L))
  }
  keep <- group %in% c(as.character(group1), as.character(group0))
  x <- x[keep]; group <- group[keep]
  obs <- mean(x[group == group1]) - mean(x[group == group0])
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  null <- vapply(seq_len(as.integer(nperm)), function(i) {
    gp <- sample(group, replace = FALSE)
    mean(x[gp == group1]) - mean(x[gp == group0])
  }, numeric(1))
  p <- switch(alternative,
    two.sided = (1 + sum(abs(null) >= abs(obs))) / (nperm + 1),
    greater = (1 + sum(null >= obs)) / (nperm + 1),
    less = (1 + sum(null <= obs)) / (nperm + 1)
  )
  list(p = p, obs = obs,
       n_group1 = sum(group == group1), n_group0 = sum(group == group0))
}
