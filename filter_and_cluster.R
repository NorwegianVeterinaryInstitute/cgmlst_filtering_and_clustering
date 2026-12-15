#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)

  if (is.na(idx)) {
    return(default)
  }

  if (idx == length(args)) {
    stop(paste("Missing value for argument:", flag), call. = FALSE)
  }

  args[idx + 1]
}

hashed_input <- get_arg("--hashed-input")
results_input <- get_arg("--results-input")
max_missing <- get_arg("--max-missing")
clustering_method <- get_arg("--clustering-method")

dissimilarity_matrix_out <- get_arg(
  "--dissimilarity-matrix",
  "dissimilarity_matrix.tsv"
)
hamming_distances_out <- get_arg("--hamming-distances", "hamming_distances.tsv")
tree_out <- get_arg("--tree", "dendrogram.nwk")
isolate_summary_out <- get_arg("--isolate-summary", "isolate_summary.tsv")
removed_assemblies_out <- get_arg(
  "--removed-assemblies",
  "removed_assemblies.tsv"
)

if (is.null(hashed_input)) {
  stop("Missing required argument: --hashed-input", call. = FALSE)
}

if (is.null(results_input)) {
  stop("Missing required argument: --results-input", call. = FALSE)
}

if (is.null(max_missing)) {
  stop("Missing required argument: --max-missing", call. = FALSE)
}

if (is.null(clustering_method)) {
  stop("Missing required argument: --clustering-method", call. = FALSE)
}

if (!clustering_method %in% c("single", "nj")) {
  stop("Invalid clustering_method. Use 'single' or 'nj'.", call. = FALSE)
}

# Load libraries
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
library(cluster)
library(purrr)
library(ape)

read_profiles <- function(path) {
  read_delim(
    path,
    delim = "\t",
    col_types = cols(.default = "c"),
    na = character()
  )
}

# Import data
hashed_data <- read_profiles(hashed_input)
results_data <- read_profiles(results_input)

for (nm in c("hashed", "results")) {
  d <- if (nm == "hashed") hashed_data else results_data
  if (!"FILE" %in% names(d)) {
    stop(paste0("The ", nm, " input must contain a FILE column."), call. = FALSE)
  }
}

# Hashed data: invalid calls are already marked as "-", so any
# blank or "-" value is treated as a missing allele
hashed_clean <- hashed_data %>%
  mutate(across(-FILE, ~ na_if(str_trim(.x), ""))) %>%
  mutate(across(-FILE, ~ na_if(.x, "-")))

# Per-isolate counts of missing alleles (hashed data)
missing_counts <- hashed_clean %>%
  transmute(
    FILE,
    total_loci = ncol(hashed_clean) - 1,
    missing_alleles = rowSums(is.na(select(., -FILE)))
  ) %>%
  mutate(called_alleles = total_loci - missing_alleles)

# Per-isolate counts of INF-calls (regular allele call data)
inf_counts <- results_data %>%
  transmute(
    FILE,
    inf_calls = rowSums(
      across(-FILE, ~ str_detect(.x, "^INF-") & !is.na(.x))
    )
  )

unmatched <- setdiff(hashed_clean$FILE, inf_counts$FILE)
if (length(unmatched) > 0) {
  warning(
    length(unmatched),
    " isolate(s) in the hashed data were not found in the allele call ",
    "results; INF-call counts are set to NA for: ",
    paste(unmatched, collapse = ", "),
    call. = FALSE
  )
}

isolate_summary <- missing_counts %>%
  left_join(inf_counts, by = "FILE") %>%
  mutate(
    status = if_else(
      missing_alleles <= as.numeric(max_missing),
      "kept",
      "removed"
    )
  )

write_delim(isolate_summary, isolate_summary_out, delim = "\t")

removed_assemblies <- isolate_summary %>%
  filter(status == "removed") %>%
  mutate(max_missing = as.numeric(max_missing)) %>%
  select(
    FILE,
    missing_alleles,
    called_alleles,
    total_loci,
    max_missing,
    inf_calls
  )

write_delim(removed_assemblies, removed_assemblies_out, delim = "\t")

# Filter out samples with too many missing alleles
kept_files <- isolate_summary$FILE[isolate_summary$status == "kept"]

data_filtered <- hashed_clean %>%
  filter(FILE %in% kept_files) %>%
  mutate(across(-FILE, as.factor)) %>%
  column_to_rownames("FILE")

if (nrow(data_filtered) < 2) {
  stop("Not enough samples after filtering (need at least 2). Adjust --max-missing to retain more samples.", call. = FALSE)
}

# Calculate dissimilarity matrix. Loci missing in all retained isolates
# carry no information and make daisy() emit min/max warnings
dissimilarity <- daisy(
  data_filtered[, colSums(!is.na(data_filtered)) > 0, drop = FALSE],
  metric = "gower"
)

dissimilarity_output <- as.data.frame(
  as.matrix(
    dissimilarity
  )
) %>%
  rownames_to_column("FILE")

write_delim(
  dissimilarity_output,
  dissimilarity_matrix_out,
  delim = "\t"
)

# Calculate hamming distance
transposed_data <- as.data.frame(as.matrix(t(data_filtered)))

hamming <- combn(colnames(transposed_data), 2, simplify = FALSE) %>%
  map_df(function(col) {
    data.frame(
      isolate1 = col[1],
      isolate2 = col[2],
      hamming = sum(
        transposed_data[, col[1]] != transposed_data[, col[2]],
        na.rm = TRUE
      ),
      compared_alleles_pair = sum(
        !is.na(transposed_data[, col[1]]) & !is.na(transposed_data[, col[2]])
      ),
      loci_with_allele_in_either_isolate = sum(
        !is.na(transposed_data[, col[1]]) | !is.na(transposed_data[, col[2]])
      ),
      loci_missing_in_either_isolate = sum(
        is.na(transposed_data[, col[1]]) | is.na(transposed_data[, col[2]])
      ),
      typed_alleles_isolate1 = sum(
        !is.na(transposed_data[, col[1]])
      ),
      typed_alleles_isolate2 = sum(
        !is.na(transposed_data[, col[2]])
      ),
      missing_alleles_isolate1 = sum(
        is.na(transposed_data[, col[1]])
      ),
      missing_alleles_isolate2 = sum(
        is.na(transposed_data[, col[2]])
      )
    )
  })

write_delim(
  hamming,
  hamming_distances_out,
  delim = "\t"
)

# Run clustering
if (clustering_method == "single") {
  tree <- as.phylo(hclust(dissimilarity, "single"))
} else {
  tree <- nj(dissimilarity)
}

write.tree(
  tree,
  tree_out
)
