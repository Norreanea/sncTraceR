# Sequence parsing and the default, explicitly inspectable pairing models.

#' Normalize DNA/RNA sequence strings to DNA alphabet.
#' @param x Character vector of sequences.
#' @return A character vector with U converted to T and invalid sequences set to NA.
#' @export
normalize_dna_sequence <- function(x) {
  nms <- names(x)
  x <- as.character(x)
  x <- chartr("U", "T", toupper(x))
  names(x) <- nms
  bad <- !is.na(x) & !grepl("^[ACGTN]+$", x)
  x[bad] <- NA_character_
  x
}

#' Extract a nucleotide sequence embedded in an identifier.
#' @param id Character identifiers.
#' @param min_length Minimum sequence length to recognize.
#' @param max_length Maximum sequence length to recognize.
#' @return A character vector of extracted DNA sequences.
#' @export
extract_seq_from_id <- function(id, min_length = 15L, max_length = 100L) {
  id <- as.character(id)
  out <- vapply(id, function(one_id) {
    if (is.na(one_id)) return(NA_character_)
    pattern <- sprintf("[ACGTUNacgtun]{%d,%d}", min_length, max_length)
    hit <- regmatches(one_id, regexpr(pattern, one_id, perl = TRUE))
    if (!length(hit) || !nzchar(hit)) return(NA_character_)
    normalize_dna_sequence(hit)
  }, character(1))
  unname(out)
}

#' Standardize small-RNA identifiers and sequences.
#' @param x Data frame containing identifiers and optionally sequences.
#' @param id_col Identifier column.
#' @param sequence_col Optional sequence column.
#' @return The input data frame with `sRNA` and `seq_dna` columns.
#' @export
normalize_srna_table <- function(x, id_col = "sRNA", sequence_col = NULL) {
  if (!is.data.frame(x)) stop("x must be a data.frame.")
  if (!id_col %in% names(x)) stop("Missing sRNA identifier column: ", id_col)

  if (is.null(sequence_col)) {
    candidates <- c("seq_dna", "sequence", "Sequence", "seq", "RNA_sequence")
    sequence_col <- candidates[candidates %in% names(x)][1]
  }

  has_sequence_col <- !is.null(sequence_col) && length(sequence_col) == 1L &&
    !is.na(sequence_col) && sequence_col %in% names(x)
  if (has_sequence_col) {
    seq_dna <- normalize_dna_sequence(x[[sequence_col]])
  } else {
    seq_dna <- extract_seq_from_id(x[[id_col]])
  }

  out <- x
  out$sRNA <- as.character(x[[id_col]])
  out$seq_dna <- seq_dna
  out
}

#' Return the reverse complement of one DNA sequence.
#' @param dna One DNA sequence.
#' @return A single reverse-complemented sequence.
#' @export
reverse_complement_dna <- function(dna) {
  if (length(dna) != 1L || is.na(dna)) return(NA_character_)
  as.character(Biostrings::reverseComplement(Biostrings::DNAString(dna)))
}

get_patterns_miRNA_canonical <- function(seq_dna) {
  if (is.na(seq_dna) || nchar(seq_dna) < 8L) return(character(0))
  s7 <- substr(seq_dna, 2L, 8L)
  s6 <- substr(seq_dna, 2L, 7L)
  c(
    "7mer-m8" = reverse_complement_dna(s7),
    # Target sequences are written 5' to 3'. A1 lies opposite guide base 1.
    "7mer-1A" = paste0(reverse_complement_dna(s6), "A"),
    "8mer-1A" = paste0(reverse_complement_dna(s7), "A")
  )
}

get_patterns_piRNA_extended <- function(seq_dna) {
  if (is.na(seq_dna) || nchar(seq_dna) < 12L) return(character(0))
  c(
    "seed_2_8" = reverse_complement_dna(substr(seq_dna, 2L, 8L)),
    "ext_2_11" = reverse_complement_dna(substr(seq_dna, 2L, 11L)),
    "ext_2_12" = reverse_complement_dna(substr(seq_dna, 2L, 12L))
  )
}

get_patterns_offset_kmer <- function(seq_dna, offset = 1L, k = 7L) {
  if (is.na(seq_dna) || nchar(seq_dna) < (offset + k - 1L)) {
    return(character(0))
  }
  s <- substr(seq_dna, offset, offset + k - 1L)
  setNames(reverse_complement_dna(s), paste0(k, "mer_off", offset))
}

#' Return the built-in target pairing model registry.
#' @return A named list of model functions.
#' @export
default_target_models <- function() {
  list(
    miRNA_canonical = function(seq_dna) {
      patterns <- get_patterns_miRNA_canonical(seq_dna)
      list(
        patterns = patterns,
        weights = c("7mer-m8" = 2, "7mer-1A" = 1, "8mer-1A" = 3),
        description = "Canonical miRNA-like 2:8 seed rules"
      )
    },
    piRNA_extended = function(seq_dna) {
      patterns <- get_patterns_piRNA_extended(seq_dna)
      list(
        patterns = patterns,
        weights = c("seed_2_8" = 1, "ext_2_11" = 3, "ext_2_12" = 4),
        description = "Extended seed plus 2:11 and 2:12 pairing rules"
      )
    },
    off1_7mer = function(seq_dna) {
      patterns <- get_patterns_offset_kmer(seq_dna, offset = 1L, k = 7L)
      list(patterns = patterns, weights = setNames(2, names(patterns)),
           description = "7-mer beginning at position 1")
    },
    off2_7mer = function(seq_dna) {
      patterns <- get_patterns_offset_kmer(seq_dna, offset = 2L, k = 7L)
      list(patterns = patterns, weights = setNames(2, names(patterns)),
           description = "7-mer beginning at position 2")
    },
    off3_7mer = function(seq_dna) {
      patterns <- get_patterns_offset_kmer(seq_dna, offset = 3L, k = 7L)
      list(patterns = patterns, weights = setNames(2, names(patterns)),
           description = "7-mer beginning at position 3")
    }
  )
}

#' Combine built-in and user-defined target pairing models.
#' @param custom_models Named list of functions returning `patterns` and `weights`.
#' @param include_defaults Whether to include the built-in models.
#' @return A named model registry.
#' @export
make_model_registry <- function(custom_models = list(), include_defaults = TRUE) {
  models <- if (isTRUE(include_defaults)) default_target_models() else list()
  if (length(custom_models)) {
    if (is.null(names(custom_models)) || any(!nzchar(names(custom_models)))) {
      stop("custom_models must be a named list of functions.")
    }
    if (!all(vapply(custom_models, is.function, logical(1)))) {
      stop("Every custom target model must be a function.")
    }
    models[names(custom_models)] <- custom_models
  }
  models
}
