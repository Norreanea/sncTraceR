test_that("activity scoring and permutation are reproducible", {
  set.seed(10)
  expr <- matrix(runif(40), nrow = 5,
                 dimnames = list(paste0("g", 1:5), paste0("c", 1:8)))
  targets <- data.frame(gene = c("g1", "g2"), weight = c(2, 1))
  a1 <- score_srna_activity(expr, targets, min_targets = 1, seed = 99)
  a2 <- score_srna_activity(expr, targets, min_targets = 1, seed = 99)
  expect_equal(a1, a2)
  p <- perm_test_delta_mean(c(1, 2, 3, 4), c("A", "A", "B", "B"), "A", "B", nperm = 50, seed = 1)
  expect_true(is.finite(p$p))
})

test_that("workflow accepts arbitrary group and sample labels", {
  expr <- matrix(seq_len(48), nrow = 6,
                 dimnames = list(paste0("g", 1:6), paste0("c", 1:8)))
  metadata <- data.frame(
    population = rep(c("parenchyma", "phagocyte"), each = 4),
    treatment = rep(c("control-X", "dose-Y"), times = 4),
    time = rep(c(24, 24, 72, 72), times = 2),
    library_id = rep(c("lib1", "lib2", "lib3", "lib4"), each = 2),
    row.names = colnames(expr), stringsAsFactors = FALSE
  )
  cache <- structure(list(
    targets = list("toy__custom" = data.frame(gene = c("g1", "g2"), weight = c(1, 1))),
    key_table = data.frame(key = "toy__custom", sRNA = "toy", model = "custom"),
    metadata = list(signature = "toy")
  ), class = "snc_target_cache")
  out <- run_activity_analysis(expr, metadata, cache,
                               population_col = "population", group_col = "treatment",
                               group1 = "dose-Y", group0 = "control-X", time_col = "time",
                               timepoints = 24, sample_col = "library_id", min_cells = 1,
                               min_targets = 1, n_bins = 2, nperm = 10)
  expect_true(nrow(out) > 0)
  expect_equal(unique(out$group1), "dose-Y")
  expect_equal(unique(out$analysis_unit), "sample_mean")
})
