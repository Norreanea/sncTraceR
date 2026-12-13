test_that("sequence parsing and custom models are flexible", {
  expect_equal(normalize_dna_sequence("aucgtt"), "ATCGTT")
  expect_equal(extract_seq_from_id("foo-GCATCGGTGGTTCAGT-bar"), "GCATCGGTGGTTCAGT")
  models <- make_model_registry(custom_models = list(custom = function(x) {
    list(patterns = c(custom = reverse_complement_dna(substr(x, 1, 7))),
         weights = c(custom = 1))
  }))
  expect_true("custom" %in% names(models))
})

test_that("target scanning aggregates transcript IDs to genes", {
  utr <- Biostrings::DNAStringSet(c(tx1 = "TTTCGTACGTAAA", tx2 = "TTTCGTACGTAAA"))
  cds <- Biostrings::DNAStringSet(c(tx1 = "AAAAAAA", tx2 = "TTTACGTACGT"))
  tx2gene <- c(tx1 = "geneA", tx2 = "geneA")
  patterns <- c(site = reverse_complement_dna("ACGTACG"))
  weights <- c(site = 1)
  out <- scan_targets_genelevel("AACGTACGTT", utr, cds, tx2gene, patterns, weights,
                                min_tx_score = 1, top_n_genes = 10)
  expect_true("geneA" %in% out$gene)
  expect_equal(out$transcript_n[out$gene == "geneA"], 2L)
})

test_that("cache carries metadata and is not tied to biological condition names", {
  utr <- Biostrings::DNAStringSet(c(tx1 = "TTTCGTACGTAAA"))
  srna <- data.frame(id = "sample-independent", sequence = "AACGTACGTT",
                     stringsAsFactors = FALSE)
  cache <- build_target_cache(srna, utr, tx2gene = c(tx1 = "geneA"),
                              id_col = "id", sequence_col = "sequence",
                              models = list(custom = function(x) list(
                                patterns = c(site = reverse_complement_dna("ACGTACG")),
                                weights = c(site = 1))))
  expect_s3_class(cache, "snc_target_cache")
  expect_equal(cache$key_table$sRNA, "sample-independent")
  expect_true(all(c("key", "sRNA", "model", "gene", "weight") %in% names(cache_to_table(cache))))
})
