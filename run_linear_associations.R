#!/usr/bin/env Rscript

###############################################################################
# Linear Association Analysis with Empirical FDR
#
# This script reads a metadata parquet file and a feature matrix parquet file,
# fits linear models for each feature against a binary grouping variable
# (adjusting for covariates), and estimates empirical FDR using permutations.
#
# Results are written as a parquet file:
#   <output_dir>/<type>/model<dataset_index>.pqt
#
# Required arguments:
#   -i / --input_dir    Directory containing "metadata" and <type> subdirectories
#   -o / --output_dir   Directory where association results will be written
#   -t / --type         Subdirectory under input_dir containing feature data
#   -k / --dataset_index  Integer index used in file names
#
# Optional arguments:
#   -n / --n_permutations Number of permutations for empirical FDR (default: 1000)
#   -s / --seed           Random seed for permutations (default: 100)
#
# Example:
#   Rscript run_linear_associations.R \
#     --input_dir ../data/functional_germany/dataset \
#     --output_dir ../data/functional_germany/associations_output \
#     --type aux \
#     --dataset_index 3 \
#     --n_permutations 1000 \
#     --seed 100
###############################################################################

suppressPackageStartupMessages({
  library(optparse)
  library(arrow)
  library(foreach)
})

option_list <- list(
  make_option(
    c("-i", "--input_dir"),
    type  = "character",
    help  = "Input dataset directory (must contain subdirs 'metadata' and TYPE). [required]",
    metavar = "DIR"
  ),
  make_option(
    c("-o", "--output_dir"),
    type  = "character",
    help  = "Output directory for association results. [required]",
    metavar = "DIR"
  ),
  make_option(
    c("-t", "--type"),
    type  = "character",
    default = "aux",
    help  = "Data type subdirectory under input_dir (either 'aux' or 'trp'). [default: %default]",
    metavar = "TYPE"
  ),
  make_option(
    c("-k", "--dataset_index"),
    type  = "integer",
    help  = "Dataset index used in file names (model<index>.pqt). [default: %default]",
    metavar = "INT"
  ),
  make_option(
    c("-n", "--n_permutations"),
    type  = "integer",
    default = 1000L,
    help  = "Number of permutations used for empirical FDR. [default: %default]",
    metavar = "INT"
  ),
  make_option(
    c("-s", "--seed"),
    type  = "integer",
    default = 100L,
    help  = "Random seed for permutations. [default: %default]",
    metavar = "INT"
  )
)

parser <- OptionParser(
  option_list = option_list,
  description = "Run linear associations for all features with empirical FDR based on permutations."
)

opt <- parse_args(parser)

# Check required options -------------------------------------------------------
required_opts <- c("input_dir", "output_dir", "dataset_index")
missing_opts  <- required_opts[!nzchar(sapply(required_opts, function(x) as.character(opt[[x]])))]
if (length(missing_opts) > 0) {
  cat("Missing required argument(s):", paste(missing_opts, collapse = ", "), "\n\n")
  print_help(parser)
  quit(status = 1)
}

input_dir       <- opt$input_dir
output_dir      <- opt$output_dir
type            <- opt$type
dataset_index   <- opt$dataset_index
n_permutations  <- opt$n_permutations
seed            <- opt$seed

cat("Running linear association analysis with the following parameters:\n")
cat("  input_dir      :", input_dir, "\n")
cat("  output_dir     :", output_dir, "\n")
cat("  type           :", type, "\n")
cat("  dataset_index  :", dataset_index, "\n")
cat("  n_permutations :", n_permutations, "\n")
cat("  seed           :", seed, "\n\n")

# -----------------------------------------------------------------------------#
# Helper functions
# -----------------------------------------------------------------------------#

run_association <- function(feature_name, feature_data, binary_group, covariates) {
  # Ensure vector inputs (allow 1-column data.frames)
  if ("data.frame" %in% class(feature_data)) {
    stopifnot(ncol(feature_data) == 1)
    feature_data <- feature_data[[1]]
  }

  if ("data.frame" %in% class(binary_group)) {
    stopifnot(ncol(binary_group) == 1)
    binary_group <- binary_group[[1]]
  }

  datamat <- data.frame(
    feature = unname(feature_data),
    group   = unname(binary_group),
    covariates,
    check.names = FALSE
  )

  datamat <- datamat[complete.cases(datamat), ]

  if (nrow(datamat) < length(binary_group)) {
    warning(sprintf(
      "Some cases were dropped due to missing data. Using %d instead of %d observations.",
      nrow(datamat), length(binary_group)
    ))
  }

  # Base model: feature ~ covariates (without group)
  lm0 <- lm(feature ~ . - group, data = datamat)

  # Full model: feature ~ group + covariates
  lm1 <- lm(feature ~ ., data = datamat)

  # Identify the row corresponding to the group term
  coef_names        <- rownames(summary(lm1)$coefficients)
  true_group_rowname <- grep("group", coef_names, value = TRUE)

  if (length(true_group_rowname) != 1L) {
    stop("Could not uniquely identify the group coefficient in model.")
  }

  anova_res <- anova(lm0, lm1)

  data.frame(
    feature = feature_name,
    group_value = sub("group", "", true_group_rowname),
    N = nrow(datamat),
    coef = lm1$coef[[true_group_rowname]],
    SE = summary(lm1)$coefficients[true_group_rowname, "Std. Error"],
    F = anova_res[2, "F"],
    p_value = anova_res[2, "Pr(>F)"],
    row.names = NULL
  )
}

run_all_associations <- function(features, binary_group, covariates) {
  # Exclude the "Sample" column and keep all other feature columns
  relevant_colnames <- grep("Sample", colnames(features), fixed = TRUE, invert = TRUE, value = TRUE)

  foreach(feature_name = relevant_colnames, .combine = rbind) %do% {
    run_association(
      feature_name  = feature_name,
      feature_data  = features[, feature_name, drop = FALSE],
      binary_group  = binary_group,
      covariates    = covariates
    )
  }
}

calculate_permutation_pvalues <- function(
  features,
  binary_group,
  covariates,
  seed,
  n_permutations = 1000L
) {
  if (!missing(seed)) {
    message(sprintf("Setting manual seed of %s", seed))
    set.seed(seed)
  }

  stopifnot(nrow(features)   == length(binary_group))
  stopifnot(nrow(covariates) == length(binary_group))

  message(sprintf("Running %d permutations", n_permutations))
  pb <- txtProgressBar(min = 0, max = n_permutations, style = 3)

  results <- foreach(k = 1:n_permutations, .combine = rbind) %do% {
    permutation <- sample(seq_along(binary_group))

    res <- run_all_associations(
      features   = features[permutation, , drop = FALSE],
      binary_group = binary_group,
      covariates = covariates
    )[["p_value"]]

    setTxtProgressBar(pb, k)
    res
  }

  close(pb)
  results
}

empirical_q <- function(p_obs, p_perm_mat) {
  if (is.null(dim(p_perm_mat)) || nrow(p_perm_mat) < 1L) {
    stop("p_perm_mat must be a matrix/data.frame with at least 1 row (permutations).")
  }

  p_obs <- as.numeric(p_obs)
  B     <- nrow(p_perm_mat)

  # Handle NA p-values
  is_na <- is.na(p_obs)
  if (all(is_na)) return(rep(NA_real_, length(p_obs)))

  p_non_na <- p_obs[!is_na]
  o        <- order(p_non_na)
  p_sorted <- p_non_na[o]

  # Expected number of false positives at threshold t:
  exp_fp_at <- function(t) {
    mean(rowSums(p_perm_mat <= t, na.rm = TRUE))
  }

  exp_fp <- vapply(p_sorted, exp_fp_at, numeric(1))

  # FDR at rank k is expected FP / # discoveries
  q_sorted <- pmin(1, exp_fp / seq_along(p_sorted))

  # Enforce monotone non-decreasing q-values
  q_sorted <- rev(cummin(rev(q_sorted)))

  q <- rep(NA_real_, length(p_obs))
  q_idx <- which(!is_na)
  q[q_idx[o]] <- q_sorted

  q
}

run_all_associations_with_fdr <- function(
  features,
  binary_group,
  covariates,
  seed          = 100L,
  n_permutations = 1000L
) {
  associations   <- run_all_associations(features, binary_group, covariates)
  perm_p_values  <- calculate_permutation_pvalues(
    features       = features,
    binary_group   = binary_group,
    covariates     = covariates,
    seed           = seed,
    n_permutations = n_permutations
  )
  associations$fdr <- empirical_q(associations[["p_value"]], perm_p_values)
  associations
}

# -----------------------------------------------------------------------------#
# Main
# -----------------------------------------------------------------------------#

metadata_path <- file.path(input_dir, "metadata", sprintf("model%d.pqt", dataset_index))
data_path     <- file.path(input_dir, type,       sprintf("model%d.pqt", dataset_index))

cat("Reading metadata from: ", metadata_path, "\n")
metadata <- read_parquet(metadata_path)

cat("Reading feature data from: ", data_path, "\n")
data <- read_parquet(data_path)

# Covariate columns (must exist in metadata)
covariate_cols <- c(
  "META.DNA.conc.ng.ul",
  "META.BATCH",
  "META.DNA.postclean.reads",
  "ANTHRO.AGE",
  "ANTHRO.Sex",
  "ANTHRO.BMI"
)

missing_covs <- setdiff(covariate_cols, colnames(metadata))
if (length(missing_covs) > 0) {
  stop("Missing covariates in metadata: ", paste(missing_covs, collapse = ", "))
}

if (!("target" %in% colnames(metadata))) {
  stop("Column 'target' not found in metadata; required as binary_group variable.")
}

covariates <- metadata[, covariate_cols, drop = FALSE]
binary_group <- metadata[["target"]]

assoc <- run_all_associations_with_fdr(
  features        = data,
  binary_group    = binary_group,
  covariates      = covariates,
  seed            = seed,
  n_permutations  = n_permutations
)

out_dir <- file.path(output_dir, type)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
}

out_path <- file.path(out_dir, sprintf("model%d.pqt", dataset_index))
cat("Writing association results to: ", out_path, "\n")
write_parquet(assoc, out_path)

cat("Done.\n")
