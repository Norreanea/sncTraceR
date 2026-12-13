as_named_dna_set <- function(x, label = "sequence set") {
  if (is.null(x)) return(NULL)
  if (!inherits(x, "DNAStringSet")) x <- Biostrings::DNAStringSet(x)
  if (is.null(names(x))) names(x) <- as.character(seq_along(x))
  if (anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x))) {
    stop(label, " needs unique, nonempty transcript identifiers.")
  }
  x
}

as_tx2gene_named <- function(x) {
  if (is.atomic(x) && !is.null(names(x))) {
    x <- data.frame(transcript = names(x), gene = unname(as.character(x)))
  }
  if (is.data.frame(x)) {
    lower <- tolower(names(x))
    tx_col <- names(x)[match(TRUE, lower %in% c("tx", "transcript", "transcript_id", "tx_id"))]
    gene_col <- names(x)[match(TRUE, lower %in% c("gene", "gene_id", "geneid"))]
    if (is.na(tx_col) || is.na(gene_col)) {
      stop("tx2gene needs transcript and gene columns.")
    }
    out <- as.character(x[[gene_col]])
    names(out) <- as.character(x[[tx_col]])
    if (anyNA(names(out)) || any(!nzchar(names(out)))) stop("Missing transcript identifier in tx2gene.")
    distinct <- !duplicated(data.frame(transcript = names(out), gene = unname(out)))
    out <- out[distinct]
    if (anyDuplicated(names(out))) stop("A transcript maps to multiple genes in tx2gene.")
    return(out)
  }
  stop("tx2gene must be a named vector or a data.frame with transcript and gene columns.")
}

#' Count weighted motif occurrences in transcript sequences.
#' @param subject_seqs DNAStringSet or character vector of sequences.
#' @param patterns_named Named motif sequences.
#' @param weights_named Motif weights named like `patterns_named`.
#' @param fixed Whether matching should require literal bases.
#' @return A named score per subject sequence.
#' @export
count_weighted_hits <- function(subject_seqs, patterns_named, weights_named,
                                fixed = FALSE) {
  subject_seqs <- as_named_dna_set(subject_seqs)
  if (is.null(subject_seqs) || !length(subject_seqs)) return(numeric(0))
  if (!length(patterns_named)) return(setNames(numeric(length(subject_seqs)), names(subject_seqs)))

  if (is.null(names(patterns_named))) names(patterns_named) <- as.character(seq_along(patterns_named))
  pattern_names <- names(patterns_named)
  weight_names <- names(weights_named)
  patterns_named <- normalize_dna_sequence(patterns_named)
  weights_named <- as.numeric(weights_named)
  names(weights_named) <- weight_names %||% names(patterns_named) %||% pattern_names
  keep <- !is.na(patterns_named) & nzchar(patterns_named) &
    names(patterns_named) %in% names(weights_named)
  patterns_named <- patterns_named[keep]
  weights_named <- weights_named[names(patterns_named)]
  if (!length(patterns_named)) return(setNames(numeric(length(subject_seqs)), names(subject_seqs)))

  score <- setNames(numeric(length(subject_seqs)), names(subject_seqs))
  for (pattern_name in names(patterns_named)) {
    pat <- Biostrings::DNAString(patterns_named[[pattern_name]])
    count <- tryCatch(
      as.integer(Biostrings::vcountPattern(pat, subject_seqs, fixed = fixed)),
      error = function(e) stop("Could not scan target sequences: ", conditionMessage(e))
    )
    score <- score + count * weights_named[[pattern_name]]
  }
  score
}

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Scan UTR/CDS sequences and aggregate transcript scores to genes.
#' @param seq_dna Small-RNA sequence used for validation and provenance.
#' @param utr_seqs UTR sequences named by transcript ID.
#' @param cds_seqs Optional CDS sequences named by transcript ID.
#' @param tx2gene_named Named transcript-to-gene map or mapping data frame.
#' @param patterns Named target motifs.
#' @param weights Motif weights.
#' @param use_cds Include CDS hits.
#' @param cds_mult CDS score multiplier.
#' @param min_tx_score Minimum transcript score.
#' @param top_n_genes Maximum number of returned genes.
#' @param aggregation Gene aggregation rule.
#' @return A data frame with gene scores and transcript counts.
#' @export
scan_targets_genelevel <- function(seq_dna, utr_seqs, cds_seqs = NULL,
                                   tx2gene_named, patterns, weights,
                                   use_cds = TRUE, cds_mult = 0.5,
                                   min_tx_score = 3, top_n_genes = 400,
                                   aggregation = c("sum", "max", "mean")) {
  aggregation <- match.arg(aggregation)
  if (length(seq_dna) != 1L || is.na(seq_dna) || !length(patterns)) {
    return(data.frame(gene = character(), weight = numeric(),
                      transcript_n = integer(), stringsAsFactors = FALSE))
  }
  utr_seqs <- as_named_dna_set(utr_seqs, "utr_seqs")
  cds_seqs <- as_named_dna_set(cds_seqs, "cds_seqs")
  tx2gene_named <- as_tx2gene_named(tx2gene_named)

  tx_score <- count_weighted_hits(utr_seqs, patterns, weights, fixed = FALSE)
  if (isTRUE(use_cds) && !is.null(cds_seqs) && length(cds_seqs)) {
    cds_score <- count_weighted_hits(cds_seqs, patterns, weights, fixed = FALSE)
    all_tx <- union(names(tx_score), names(cds_score))
    combined <- setNames(numeric(length(all_tx)), all_tx)
    combined[names(tx_score)] <- combined[names(tx_score)] + tx_score
    combined[names(cds_score)] <- combined[names(cds_score)] + cds_mult * cds_score
    tx_score <- combined
  }

  tx_keep <- names(tx_score)[is.finite(tx_score) & tx_score >= min_tx_score]
  if (!length(tx_keep)) {
    return(data.frame(gene = character(), weight = numeric(),
                      transcript_n = integer(), stringsAsFactors = FALSE))
  }
  gene <- unname(tx2gene_named[tx_keep])
  ok <- !is.na(gene) & nzchar(gene)
  if (!any(ok)) {
    return(data.frame(gene = character(), weight = numeric(),
                      transcript_n = integer(), stringsAsFactors = FALSE))
  }

  by_gene <- split(tx_score[tx_keep[ok]], gene[ok])
  agg <- vapply(by_gene, function(z) {
    switch(aggregation, sum = sum(z), max = max(z), mean = mean(z))
  }, numeric(1))
  transcript_n <- vapply(by_gene, length, integer(1))
  ord <- order(agg, decreasing = TRUE)
  ord <- ord[seq_len(min(length(ord), as.integer(top_n_genes)))]
  data.frame(
    gene = names(agg)[ord],
    weight = unname(agg[ord]),
    transcript_n = unname(transcript_n[ord]),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' Build or validate a reproducible target cache.
#' @param srna_table Small-RNA table with identifiers and sequences.
#' @param utr_seqs UTR sequences.
#' @param cds_seqs Optional CDS sequences.
#' @param tx2gene Transcript-to-gene mapping.
#' @param models Named target-model registry.
#' @param expressed_genes Optional expression-space filter.
#' @param use_cds Include CDS hits.
#' @param cds_mult CDS score multiplier.
#' @param min_tx_score Minimum transcript score.
#' @param top_n_genes Maximum genes per target set.
#' @param aggregation Gene aggregation rule.
#' @param cache_path Optional RDS path.
#' @param force Rebuild an existing cache.
#' @param id_col Small-RNA identifier column.
#' @param sequence_col Optional sequence column.
#' @return An `snc_target_cache` object.
#' @examples
#' small <- data.frame(sRNA = "guide1", sequence = "AACGTTGCT")
#' utr <- c(tx1 = "TTGCAACGTATT", tx2 = "GCAACGTACC", tx3 = "CCCCCCCCCCC")
#' targets <- build_target_cache(
#'   srna_table = small, utr_seqs = utr,
#'   tx2gene = c(tx1 = "g1", tx2 = "g2", tx3 = "g3"),
#'   models = default_target_models()["miRNA_canonical"]
#' )
#' cache_to_table(targets)
#' @export
build_target_cache <- function(srna_table, utr_seqs, cds_seqs = NULL, tx2gene,
                               models = default_target_models(),
                               expressed_genes = NULL, use_cds = TRUE,
                               cds_mult = 0.5, min_tx_score = 3,
                               top_n_genes = 400, aggregation = "sum",
                               cache_path = NULL, force = FALSE,
                               id_col = "sRNA", sequence_col = NULL) {
  srna_table <- normalize_srna_table(srna_table, id_col = id_col,
                                     sequence_col = sequence_col)
  if (!all(c("sRNA", "seq_dna") %in% names(srna_table))) {
    stop("srna_table must contain sRNA and sequence information.")
  }
  if (anyNA(srna_table$sRNA) || any(!nzchar(trimws(srna_table$sRNA))) || anyDuplicated(srna_table$sRNA)) {
    stop("Each small RNA needs a unique, nonempty identifier.")
  }
  if (!length(models) || is.null(names(models)) || anyNA(names(models)) ||
      any(!nzchar(names(models))) || anyDuplicated(names(models))) {
    stop("models must have unique, nonempty names.")
  }
  if (!all(vapply(models, is.function, logical(1)))) stop("models must contain functions.")
  utr_seqs <- as_named_dna_set(utr_seqs, "utr_seqs")
  cds_seqs <- as_named_dna_set(cds_seqs, "cds_seqs")
  tx2gene_named <- as_tx2gene_named(tx2gene)

  # Hash the motifs and weights actually used, including custom model parameters.
  definitions <- lapply(srna_table$seq_dna, function(seq_dna) {
    if (is.na(seq_dna)) return(NULL)
    lapply(models, function(model) model(seq_dna))
  })
  signature <- digest::digest(list(
    format_version = 2L, definitions = definitions,
    srna = srna_table[, c("sRNA", "seq_dna"), drop = FALSE],
    utr_names = names(utr_seqs), utr = as.character(utr_seqs),
    cds_names = names(cds_seqs), cds = if (!is.null(cds_seqs) && length(cds_seqs)) as.character(cds_seqs),
    tx2gene = tx2gene_named, models = names(models), use_cds = use_cds,
    cds_mult = cds_mult, min_tx_score = min_tx_score,
    top_n_genes = top_n_genes, aggregation = aggregation,
    expressed_genes = expressed_genes
  ), algo = "xxhash64")

  if (!is.null(cache_path) && file.exists(cache_path) && !isTRUE(force)) {
    cached <- readRDS(cache_path)
    if (inherits(cached, "snc_target_cache") && identical(cached$metadata$signature, signature)) {
      return(cached)
    }
  }

  targets <- list()
  key_table <- list()
  for (i in seq_len(nrow(srna_table))) {
    sid <- srna_table$sRNA[[i]]
    seq_dna <- srna_table$seq_dna[[i]]
    if (is.na(seq_dna)) next
    for (model_name in names(models)) {
      definition <- definitions[[i]][[model_name]]
      if (!is.list(definition) || is.null(definition$patterns) || is.null(definition$weights)) {
        stop("Model '", model_name, "' must return patterns and weights.")
      }
      target_table <- scan_targets_genelevel(
        seq_dna = seq_dna, utr_seqs = utr_seqs, cds_seqs = cds_seqs,
        tx2gene_named = tx2gene_named, patterns = definition$patterns,
        weights = definition$weights, use_cds = use_cds, cds_mult = cds_mult,
        min_tx_score = min_tx_score,
        top_n_genes = if (is.null(expressed_genes)) top_n_genes else length(tx2gene_named),
        aggregation = aggregation
      )
      if (!is.null(expressed_genes)) {
        target_table <- target_table[target_table$gene %in% expressed_genes, , drop = FALSE]
        target_table <- utils::head(target_table, top_n_genes)
      }
      key <- paste0(sid, "__", model_name)
      if (!is.null(targets[[key]])) stop("Conflicting small RNA and model key: ", key)
      targets[[key]] <- target_table
      key_table[[length(key_table) + 1L]] <- data.frame(
        key = key, sRNA = sid, model = model_name,
        n_targets = nrow(target_table), stringsAsFactors = FALSE
      )
    }
  }
  key_table <- if (length(key_table)) do.call(rbind, key_table) else
    data.frame(key = character(), sRNA = character(), model = character(),
               n_targets = integer(), stringsAsFactors = FALSE)
  out <- structure(list(
    targets = targets,
    key_table = key_table,
    metadata = list(signature = signature, parameters = list(
      use_cds = use_cds, cds_mult = cds_mult, min_tx_score = min_tx_score,
      top_n_genes = top_n_genes, aggregation = aggregation,
      models = names(models)
    ))
  ), class = "snc_target_cache")
  if (!is.null(cache_path)) {
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    stage <- tempfile(".targets-", tmpdir = dirname(cache_path))
    on.exit(unlink(stage), add = TRUE)
    saveRDS(out, stage)
    if (!file.rename(stage, cache_path)) stop("Could not publish cache: ", cache_path)
  }
  out
}

#' Flatten an `snc_target_cache` object to a target table.
#' @param cache An `snc_target_cache` object.
#' @return A data frame with one row per target gene and model.
#' @export
cache_to_table <- function(cache) {
  if (!inherits(cache, "snc_target_cache")) stop("cache must be an snc_target_cache object.")
  rows <- lapply(names(cache$targets), function(key) {
    x <- cache$targets[[key]]
    if (!nrow(x)) return(NULL)
    meta <- cache$key_table[match(key, cache$key_table$key), , drop = FALSE]
    meta <- meta[rep(1L, nrow(x)), c("key", "sRNA", "model"), drop = FALSE]
    rownames(meta) <- NULL
    rownames(x) <- NULL
    cbind(meta, x)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame(key=character(), sRNA=character(), model=character(), gene=character(), weight=numeric(), transcript_n=integer()))
  do.call(rbind, rows)
}
