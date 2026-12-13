# sncTraceR

**R package name:** `sncRNAActivity`

sncTraceR predicts candidate targets of small noncoding RNAs and estimates regulatory activity from expression of those targets. It accepts transcript sequences, transcript-to-gene assignments and a gene-by-cell or gene-by-sample expression matrix. It supports tRNA-derived fragments and custom target models.

## Install from a local source checkout

Use R 4.1 or newer. Install Biostrings from Bioconductor, then install the package from its repository root.

```r
install.packages(c("BiocManager", "remotes", "digest"))
BiocManager::install("Biostrings", ask = FALSE, update = FALSE)
remotes::install_local(".", dependencies = NA, upgrade = "never")
```

## Predict targets

Provide the small RNA and each transcript sequence in the biological 5′ to 3′ direction. Use named sequence vectors or Biostrings objects. Names must match transcript IDs in `tx2gene`. The following synthetic example recovers g1 and g2.

```r
library(sncRNAActivity)

small <- data.frame(sRNA = "guide1", sequence = "AACGTTGCT")
utr <- c(tx1 = "TTGCAACGTATT", tx2 = "GCAACGTACC", tx3 = "CCCCCCCCCCC")
targets <- build_target_cache(
  srna_table = small, utr_seqs = utr,
  tx2gene = c(tx1 = "g1", tx2 = "g2", tx3 = "g3"),
  models = default_target_models()["miRNA_canonical"]
)
cache_to_table(targets)
```

The five built-in models cover canonical miRNA sites, extended pairing at guide bases 2–11 and 2–12, and three seven-base offsets. A1 is the A immediately **after** the reverse-complement seed in the target. Motif weights are additive, including nested matches. Multiple transcripts per gene can be aggregated by sum, maximum or mean. Use `make_model_registry()` to supply your own models. A motif match alone cannot identify the bound protein or establish cleavage.

## Compare activity between groups

Continue with the target set from the preceding example. Use normalized expression and metadata indexed by cell or sample ID. This toy example uses one column per biological sample and lowers the target threshold for illustration.

```r
set.seed(12)
expr <- matrix(runif(120 * 8), nrow = 120,
               dimnames = list(paste0("g", 1:120), paste0("sample", 1:8)))
metadata <- data.frame(
  population = "Example", condition = rep(c("control", "treated"), each = 4),
  sample_id = colnames(expr), row.names = colnames(expr)
)
result <- run_activity_analysis(
  expr_mat = expr, metadata = metadata, target_cache = targets,
  population_col = "population", group_col = "condition",
  group1 = "treated", group0 = "control", sample_col = "sample_id",
  min_cells = 1, min_targets = 2, n_bins = 3, nperm = 99
)
result[, c("sRNA", "model", "n_group1", "n_group0", "delta_group1_minus_group0")]
```

In repression mode, activity is the mean expression of expression-matched controls minus weighted target expression. A positive contrast means a higher score in `group1`. In activation mode the sign reverses. Scores are indirect estimates and depend on target model, reference coverage, normalization and control selection.

For single-cell data, set `sample_col` to the biological replicate ID. The package compares mean scores per replicate within each population and time point. It omits the unpaired permutation p-value when either arm has fewer than two units or sample IDs overlap between arms. Without `sample_col`, the analysis unit is an expression column. Cell-level results from a shared biological sample are exploratory. BH adjustment is within each small-RNA/model combination across returned strata.

## Reproducibility

The target cache records the sequence inputs, evaluated motif definitions, weights and filtering settings. Version 0.1.1 corrects the A1 motif orientation and applies expression eligibility before the top-gene cutoff. Rebuild older downstream analyses before comparing results across versions. [Changes](NEWS.md)

Install `testthat` and run `testthat::test_local(".")`. A synthetic benchmark is in [benchmarks/benchmark_synthetic.R](benchmarks/benchmark_synthetic.R). The code is distributed under the [MIT license](LICENSE.md).
