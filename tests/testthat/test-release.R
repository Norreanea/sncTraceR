test_that("canonical A1 follows the target seed match in 5-prime orientation", {
  model <- default_target_models()$miRNA_canonical("AACGTTGCT")
  expect_equal(model$patterns, c("7mer-m8" = "GCAACGT", "7mer-1A" = "CAACGTA",
                                "8mer-1A" = "GCAACGTA"))
})

test_that("changing the actual model under a reused name invalidates the cache", {
  p <- tempfile(fileext = ".rds")
  cache <- function(pattern) {
    build_target_cache(data.frame(sRNA = "s", sequence = "ACGTACGT"),
      utr_seqs = c(t = "CCCCCCCC"), tx2gene = c(t = "g"), cache_path = p,
      models = list(custom = function(q) list(patterns = c(hit = pattern),
                                              weights = c(hit = 1))),
      min_tx_score = 1)
  }
  a <- cache("CCCC")
  b <- cache("GGGG")
  expect_equal(a$key_table$n_targets, 1L)
  expect_equal(b$key_table$n_targets, 0L)
  expect_identical(b, readRDS(p))
  expect_error(build_target_cache(data.frame(sRNA = c("s","s"), sequence = "ACGTACGT"),
                     c(t = "AAAA"), tx2gene = c(t = "g")), "unique")
})

test_that("sample means use sample identities and preserve expression column names", {
  mat <- matrix(seq_len(96), 12, dimnames = list(paste0("g", 1:12), paste0("x", 1:8)))
  md <- data.frame(type = "tissue", condition = rep(c("A", "B"), each = 4),
                   donor = rep(1:4, each = 2), row.names = colnames(mat))
  targets <- list("id__motif" = data.frame(gene = c("g1","g7"), weight = c(1,2)))
  expect_identical(names(weighted_mean_expr(mat, "g1", c(g1 = 2))), colnames(mat))
  run <- function(data) run_activity_analysis(mat, data, targets, "type", "condition",
       "B", "A", sample_col = "donor", min_cells = 1, min_targets = 1, n_bins = 2, nperm = 19)
  out <- run(md[8:1, ])
  expect_equal(out$n_group1, 2L)
  expect_true(is.finite(out$perm_p))
  md$donor <- md$condition
  expect_true(is.na(run(md)$perm_p))
  md$donor[1] <- NA
  expect_error(run(md), "Missing biological")
})

test_that("gene eligibility is applied before taking the highest scoring genes", {
  result <- build_target_cache(
    data.frame(sRNA = "id", sequence = "ACGTACGT"),
    c(t1 = "CCCCCC", t2 = "CCC"), tx2gene = c(t1 = "A", t2 = "B"),
    models = list(custom = function(q) list(patterns = c(x = "CC"), weights = c(x = 1))),
    min_tx_score = 1, top_n_genes = 1, expressed_genes = "B"
  )
  expect_identical(cache_to_table(result)$gene, "B")
})
