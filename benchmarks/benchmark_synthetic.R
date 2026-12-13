# Minimal reproducible benchmark for the package's sequence scanner and scorer.
# Run from the package directory after installing/loading sncRNAActivity.

if (!requireNamespace("sncRNAActivity", quietly = TRUE)) {
  if (requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
  } else {
    stop("Install sncRNAActivity first, or install pkgload to load the source package.")
  }
}

set.seed(1)
n_tx <- 1000L
n_cells <- 500L
tx_names <- paste0("tx", seq_len(n_tx))
utr <- Biostrings::DNAStringSet(replicate(n_tx, paste(sample(c("A", "C", "G", "T"), 120, TRUE), collapse = "")))
names(utr) <- tx_names
cds <- Biostrings::DNAStringSet(replicate(n_tx, paste(sample(c("A", "C", "G", "T"), 180, TRUE), collapse = "")))
names(cds) <- tx_names
tx2gene <- setNames(paste0("g", rep(seq_len(n_tx / 2), each = 2)), tx_names)
expr <- matrix(rexp(250L * n_cells), nrow = 250L,
               dimnames = list(paste0("g", seq_len(250L)), paste0("cell", seq_len(n_cells))))
srnas <- data.frame(sRNA = paste0("srna", 1:10),
                    sequence = replicate(10, paste(sample(c("A", "C", "G", "T"), 32, TRUE), collapse = "")),
                    stringsAsFactors = FALSE)

timed <- function(label, expression) {
  t <- system.time(value <- eval(substitute(expression)))
  data.frame(task = label, elapsed_sec = unname(t[["elapsed"]]),
             value_size = as.numeric(object.size(value)), stringsAsFactors = FALSE)
}

timings <- rbind(
  timed("build_target_cache", sncRNAActivity::build_target_cache(
    srnas, utr, cds, tx2gene, expressed_genes = rownames(expr),
    min_tx_score = 1, top_n_genes = 100
  )),
  timed("activity_score", sncRNAActivity::score_srna_activity(
    expr, data.frame(gene = paste0("g", 1:25), weight = 1),
    min_targets = 10, n_bins = 24
  ))
)
print(timings)
