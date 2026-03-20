#!/usr/bin/env Rscript

strip_extension <- function(path) {
  sub("\\.[^.]+$", "", path)
}

csv_escape <- function(value) {
  value <- if (is.null(value) || is.na(value)) "" else as.character(value)
  value <- gsub('"', '""', value, fixed = TRUE)
  paste0('"', value, '"')
}

usage <- function(message = NULL) {
  if (!is.null(message)) {
    cat(message, "\n", sep = "")
  }
  cat(
    "Usage: compare_kmeans_centroids.R <data.csv> [centers] [iterations] [--batch-size=<count>] [--tolerance=<value>] [--output=<path>]\n",
    "\n",
    "Arguments:\n",
    "  data.csv    CSV dataset exported by compare_kmeans_centroids.pl\n",
    "  centers     Number of centroids to fit (default: floor(sqrt(row_count)))\n",
    "  iterations  Maximum kmeans iterations (default: 200)\n",
    "\n",
    "Options:\n",
    "  --batch-size  Mini-batch size (default: min(256, row_count))\n",
    "  --tolerance   Mini-batch tolerance (default: 1e-3)\n",
    "  --output      Output centroid CSV path (default: <data>_centroids_r.csv)\n",
    sep = ""
  )
  quit(status = if (is.null(message)) 0 else 1)
}

format_vector <- function(row_values) {
  paste0("[", paste(sprintf("%.6f", row_values), collapse = " "), "]")
}

write_centroids_csv <- function(path, full_centers, minibatch_centers) {
  num_cols <- ncol(full_centers)
  header_cols <- c("method", paste0("C", seq_len(num_cols)))
  full_table <- cbind(method = "full", round(full_centers, 6))
  mini_table <- cbind(method = "mini", round(minibatch_centers, 6))
  output_table <- rbind(full_table, mini_table)

  write.table(
    output_table,
    file = path,
    sep = ",",
    row.names = FALSE,
    col.names = header_cols,
    quote = FALSE
  )
}

assign_clusters <- function(data_matrix, centroids) {
  distance_matrix <- sapply(
    seq_len(nrow(centroids)),
    function(center_index) {
      deltas <- sweep(data_matrix, 2, centroids[center_index, ], "-")
      rowSums(deltas * deltas)
    }
  )

  if (is.null(dim(distance_matrix))) {
    distance_matrix <- matrix(distance_matrix, ncol = 1)
  }

  assignments <- max.col(-distance_matrix, ties.method = "first")
  sizes <- tabulate(assignments, nbins = nrow(centroids))

  list(
    assignments = assignments,
    sizes = sizes,
    distance_sq = distance_matrix[cbind(seq_len(nrow(data_matrix)), assignments)]
  )
}

repair_empty_centroids <- function(data_matrix, centroids) {
  cluster_info <- assign_clusters(data_matrix, centroids)
  empty_clusters <- which(cluster_info$sizes == 0L)

  if (!length(empty_clusters)) {
    return(list(
      centroids = centroids,
      assignments = cluster_info$assignments,
      sizes = cluster_info$sizes,
      reinitialized = 0L
    ))
  }

  replacement_indices <- sample.int(nrow(data_matrix), length(empty_clusters), replace = FALSE)
  repaired_centroids <- centroids

  for (offset in seq_along(empty_clusters)) {
    repaired_centroids[empty_clusters[[offset]], ] <- data_matrix[replacement_indices[[offset]], ]
  }

  repaired_info <- assign_clusters(data_matrix, repaired_centroids)
  list(
    centroids = repaired_centroids,
    assignments = repaired_info$assignments,
    sizes = repaired_info$sizes,
    reinitialized = length(empty_clusters)
  )
}

centroid_from_assignments <- function(data_matrix, assignments, centroid_count) {
  centroids <- matrix(0, nrow = centroid_count, ncol = ncol(data_matrix))

  for (cluster_index in seq_len(centroid_count)) {
    member_indices <- which(assignments == cluster_index)
    if (length(member_indices)) {
      centroids[cluster_index, ] <- colMeans(data_matrix[member_indices, , drop = FALSE])
    }
  }

  centroids
}

refine_minibatch_centroids <- function(data_matrix, initial_centroids) {
  refined_centroids <- initial_centroids
  cluster_info <- NULL

  for (repair_pass in seq_len(nrow(initial_centroids))) {
    repaired <- repair_empty_centroids(data_matrix, refined_centroids)
    cluster_info <- repaired
    refined_centroids <- centroid_from_assignments(
      data_matrix,
      cluster_info$assignments,
      nrow(initial_centroids)
    )

    reassigned <- assign_clusters(data_matrix, refined_centroids)
    if (!any(reassigned$sizes == 0L)) {
      cluster_info <- reassigned
      refined_centroids <- centroid_from_assignments(
        data_matrix,
        cluster_info$assignments,
        nrow(initial_centroids)
      )
      break
    }
  }

  list(
    centers = refined_centroids,
    assignments = cluster_info$assignments,
    sizes = cluster_info$sizes,
    tot_withinss = sum(assign_clusters(data_matrix, refined_centroids)$distance_sq)
  )
}

assignment_sse <- function(data_matrix, centroids) {
  min_distance_sq <- rep(Inf, nrow(data_matrix))

  for (center_index in seq_len(nrow(centroids))) {
    deltas <- sweep(data_matrix, 2, centroids[center_index, ], "-")
    distance_sq <- rowSums(deltas * deltas)
    min_distance_sq <- pmin(min_distance_sq, distance_sq)
  }

  sum(min_distance_sq)
}

args <- commandArgs(trailingOnly = TRUE)

batch_size <- NULL
tolerance <- 1e-3
output_path <- NULL
positional_args <- character()

for (arg in args) {
  if (arg %in% c("-h", "--help")) {
    usage()
  } else if (startsWith(arg, "--batch-size=")) {
    batch_size <- as.integer(sub("^--batch-size=", "", arg))
  } else if (startsWith(arg, "--tolerance=")) {
    tolerance <- as.numeric(sub("^--tolerance=", "", arg))
  } else if (startsWith(arg, "--output=")) {
    output_path <- sub("^--output=", "", arg)
  } else {
    positional_args <- c(positional_args, arg)
  }
}

if (length(positional_args) < 1) {
  usage("Missing required data.csv argument")
}

data_path <- positional_args[[1]]
if (!file.exists(data_path)) {
  usage(sprintf("Input file '%s' does not exist", data_path))
}

if (!requireNamespace("ClusterR", quietly = TRUE)) {
  usage("ClusterR is required for mini-batch kmeans; install it with install.packages('ClusterR')")
}

load_timing <- system.time({
  data <- read.csv(data_path, check.names = FALSE)
})

data_matrix <- data.matrix(data)

row_count <- nrow(data)
if (row_count < 1) {
  usage("Input CSV must contain at least one data row")
}

centers <- if (length(positional_args) >= 2) as.integer(positional_args[[2]]) else floor(sqrt(row_count))
iterations <- if (length(positional_args) >= 3) as.integer(positional_args[[3]]) else 200L
output_path <- if (!is.null(output_path)) output_path else paste0(strip_extension(data_path), "_centroids_r.csv")
batch_size <- if (!is.null(batch_size)) batch_size else min(256L, row_count)

if (is.na(centers) || centers <= 0) {
  usage("centers must be a positive integer")
}

if (centers > row_count) {
  usage("centers cannot exceed the number of data rows")
}

if (is.na(iterations) || iterations <= 0) {
  usage("iterations must be a positive integer")
}

if (is.na(batch_size) || batch_size <= 0) {
  usage("batch-size must be a positive integer")
}

if (batch_size > row_count) {
  batch_size <- row_count
}

if (is.na(tolerance) || tolerance < 0) {
  usage("tolerance must be a non-negative number")
}

full_fit_timing <- system.time({
  fit <- kmeans(data_matrix, centers = centers, iter.max = iterations, nstart = 1,algorithm = "Lloyd")
})

minibatch_fit_timing <- system.time({
  minibatch_fit <- ClusterR::MiniBatchKmeans(
    data_matrix,
    clusters = centers,
    batch_size = batch_size,
    num_init = 1,
    max_iters = iterations,
    initializer = "kmeans++",
    verbose = FALSE,
    tol = tolerance,
    tol_opt = TRUE
  )
})

minibatch_refine_timing <- system.time({
  minibatch_refined_fit <- refine_minibatch_centroids(
    data_matrix,
    minibatch_fit$centroids
  )
})

write_timing <- system.time({
  write_centroids_csv(output_path, fit$centers, minibatch_refined_fit$centers)
})

total_ss <- sum(scale(data_matrix, scale = FALSE)^2)
full_r2 <- 1 - fit$tot.withinss / total_ss
minibatch_sse <- minibatch_refined_fit$tot_withinss
minibatch_r2 <- 1 - minibatch_sse / total_ss
minibatch_total_timing <-
  minibatch_fit_timing[["elapsed"]] + minibatch_refine_timing[["elapsed"]]
total_elapsed <-
  load_timing[["elapsed"]] +
  full_fit_timing[["elapsed"]] +
  minibatch_total_timing +
  write_timing[["elapsed"]]

cat(sprintf("Loaded data: %s\n", data_path))
cat(sprintf("  items:         %d\n", row_count))
cat(sprintf("  dimension:     %d\n", ncol(data)))
cat(sprintf("  centroids:     %d\n", centers))
cat(sprintf("  iterations:    %d\n", iterations))
cat(sprintf("  batch size:    %d\n", batch_size))
cat(sprintf("  tolerance:     %g\n", tolerance))
cat("\n")
cat("Timing:\n")
cat(sprintf("  load csv:      %.6f seconds\n", load_timing[["elapsed"]]))
cat(sprintf("  R kmeans fit:  %.6f seconds\n", full_fit_timing[["elapsed"]]))
cat(sprintf("  R mini-batch:  %.6f seconds\n", minibatch_fit_timing[["elapsed"]]))
cat(sprintf("  R mb refine:   %.6f seconds\n", minibatch_refine_timing[["elapsed"]]))
cat(sprintf("  R mb total:    %.6f seconds\n", minibatch_total_timing))
cat(sprintf("  write csv:     %.6f seconds\n", write_timing[["elapsed"]]))
cat(sprintf("  total:         %.6f seconds\n", total_elapsed))
cat("\n")
cat("R2:\n")
cat(sprintf("  R kmeans:      %.6f\n", full_r2))
cat(sprintf("  R mini-batch:  %.6f\n", minibatch_r2))
cat(sprintf("Wrote R centroids to %s\n", output_path))