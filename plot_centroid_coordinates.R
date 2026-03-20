#!/usr/bin/env Rscript

strip_extension <- function(path) {
  sub("\\.[^.]+$", "", path)
}

usage <- function(message = NULL) {
  if (!is.null(message)) {
    cat(message, "\n", sep = "")
  }

  cat(
    "Usage:\n",
    "  plot_centroid_coordinates.R [base-name] [--perl=<path>] [--r=<path>] [--pure=<path>] [--output=<path>] [--density-output=<path>] [--violin-output=<path>] [--match-heatmap-output=<path>] [--match-ecdf-output=<path>] [--absdiff-output=<path>]\n",
    "  plot_centroid_coordinates.R <perl.csv> <r.csv> <pure.csv> [--output=<path>] [--density-output=<path>] [--violin-output=<path>] [--match-heatmap-output=<path>] [--match-ecdf-output=<path>] [--absdiff-output=<path>]\n",
    "\n",
    "Defaults from base-name:\n",
    "  perl  -> <base>_centroids_perl.csv\n",
    "  r     -> <base>_centroids_r.csv\n",
    "  pure  -> first existing of <base>_centroids_r_pure.csv, <base>_centroids_pure_r.csv, <base>_centroids_pure.csv\n",
    "  output-> <base>_centroid_coordinates.png\n",
    "  density-> <base>_centroid_coordinate_density.png\n",
    "  violin -> <base>_centroid_coordinate_violin.png\n",
    "  match heatmap -> <base>_matched_centroid_distance_heatmap.png\n",
    "  match ecdf    -> <base>_matched_centroid_distance_ecdf.png\n",
    "  abs diff      -> <base>_matched_centroid_absdiff_heatmap.png\n",
    sep = ""
  )

  quit(status = if (is.null(message)) 0 else 1)
}

resolve_pure_path <- function(base_name) {
  candidates <- c(
    paste0(base_name, "_centroids_r_pure.csv"),
    paste0(base_name, "_centroids_pure_r.csv"),
    paste0(base_name, "_centroids_pure.csv")
  )

  existing <- candidates[file.exists(candidates)]
  if (length(existing)) {
    return(existing[[1]])
  }

  NULL
}

normalize_method <- function(method_values) {
  normalized <- tolower(trimws(as.character(method_values)))
  normalized[normalized == "mini"] <- "batch"
  normalized[normalized == "minibatch"] <- "batch"
  normalized[normalized == "mini_batch"] <- "batch"
  normalized
}

read_centroid_table <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Input file '%s' does not exist", path), call. = FALSE)
  }

  data <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)

  if (!"method" %in% names(data)) {
    stop(sprintf("Input file '%s' must contain a 'method' column", path), call. = FALSE)
  }

  coordinate_columns <- grep("^C[0-9]+$", names(data), value = TRUE)
  if (!length(coordinate_columns)) {
    stop(sprintf("Input file '%s' does not contain centroid coordinate columns named C1, C2, ...", path), call. = FALSE)
  }

  methods <- normalize_method(data$method)
  if (!all(methods %in% c("full", "batch"))) {
    bad_methods <- unique(methods[!methods %in% c("full", "batch")])
    stop(
      sprintf(
        "Input file '%s' has unsupported method values: %s",
        path,
        paste(bad_methods, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  list(data = data, coordinate_columns = coordinate_columns, methods = methods)
}

read_centroid_csv <- function(path, language_label) {
  centroid_table <- read_centroid_table(path)
  data <- centroid_table$data
  coordinate_columns <- centroid_table$coordinate_columns
  methods <- centroid_table$methods

  split_tables <- split(data, methods)
  long_frames <- list()

  for (method_name in c("full", "batch")) {
    method_table <- split_tables[[method_name]]
    if (is.null(method_table) || !nrow(method_table)) {
      next
    }

    coordinate_matrix <- as.matrix(method_table[, coordinate_columns, drop = FALSE])
    mode(coordinate_matrix) <- "numeric"
    centroid_ids <- seq_len(nrow(coordinate_matrix))

    method_long <- do.call(
      rbind,
      lapply(centroid_ids, function(centroid_id) {
        data.frame(
          language = language_label,
          method = method_name,
          centroid_id = centroid_id,
          dimension = seq_along(coordinate_columns),
          coordinate = as.numeric(coordinate_matrix[centroid_id, ]),
          stringsAsFactors = FALSE
        )
      })
    )

    long_frames[[method_name]] <- method_long
  }

  if (!length(long_frames)) {
    stop(sprintf("Input file '%s' did not contain any centroid rows", path), call. = FALSE)
  }

  do.call(rbind, long_frames)
}

read_centroid_sets <- function(path, language_label) {
  centroid_table <- read_centroid_table(path)
  data <- centroid_table$data
  coordinate_columns <- centroid_table$coordinate_columns
  methods <- centroid_table$methods
  centroid_sets <- list()

  for (method_name in c("full", "batch")) {
    method_rows <- data[methods == method_name, coordinate_columns, drop = FALSE]
    if (!nrow(method_rows)) {
      next
    }

    centroid_matrix <- as.matrix(method_rows)
    mode(centroid_matrix) <- "numeric"
    centroid_sets[[paste(language_label, method_name, sep = " | ")]] <- list(
      label = paste(language_label, method_name),
      language = language_label,
      method = method_name,
      matrix = centroid_matrix
    )
  }

  centroid_sets
}

euclidean_distance_matrix <- function(matrix_a, matrix_b) {
  a_sq <- rowSums(matrix_a * matrix_a)
  b_sq <- rowSums(matrix_b * matrix_b)
  squared <- outer(a_sq, b_sq, "+") - 2 * tcrossprod(matrix_a, matrix_b)
  sqrt(pmax(squared, 0))
}

solve_linear_sum_assignment <- function(cost_matrix) {
  row_count <- nrow(cost_matrix)
  col_count <- ncol(cost_matrix)

  if (!row_count || !col_count) {
    return(integer())
  }

  if (row_count > col_count) {
    stop("solve_linear_sum_assignment requires row_count <= col_count", call. = FALSE)
  }

  u <- numeric(row_count + 1L)
  v <- numeric(col_count + 1L)
  p <- integer(col_count + 1L)
  way <- integer(col_count + 1L)

  for (row_index in seq_len(row_count)) {
    p[1] <- row_index
    col0 <- 1L
    minv <- rep(Inf, col_count + 1L)
    used <- rep(FALSE, col_count + 1L)
    way[] <- 0L

    repeat {
      used[col0] <- TRUE
      current_row <- p[col0]
      delta <- Inf
      col1 <- 1L

      for (col_index in 2:(col_count + 1L)) {
        if (used[[col_index]]) {
          next
        }

        current_cost <- cost_matrix[current_row, col_index - 1L] - u[current_row + 1L] - v[[col_index]]
        if (current_cost < minv[[col_index]]) {
          minv[[col_index]] <- current_cost
          way[[col_index]] <- col0
        }

        if (minv[[col_index]] < delta) {
          delta <- minv[[col_index]]
          col1 <- col_index
        }
      }

      for (col_index in seq_len(col_count + 1L)) {
        if (used[[col_index]]) {
          u[p[[col_index]] + 1L] <- u[p[[col_index]] + 1L] + delta
          v[[col_index]] <- v[[col_index]] - delta
        } else {
          minv[[col_index]] <- minv[[col_index]] - delta
        }
      }

      col0 <- col1
      if (p[[col0]] == 0L) {
        break
      }
    }

    repeat {
      col1 <- way[[col0]]
      p[[col0]] <- p[[col1]]
      col0 <- col1
      if (col0 == 1L) {
        break
      }
    }
  }

  assignment <- integer(row_count)
  for (col_index in 2:(col_count + 1L)) {
    if (p[[col_index]] != 0L) {
      assignment[[p[[col_index]]]] <- col_index - 1L
    }
  }

  assignment
}

match_centroids_hungarian <- function(distance_matrix) {
  row_count <- nrow(distance_matrix)
  col_count <- ncol(distance_matrix)

  if (row_count <= col_count) {
    matched_rows <- seq_len(row_count)
    matched_cols <- solve_linear_sum_assignment(distance_matrix)
  } else {
    matched_cols <- seq_len(col_count)
    matched_rows <- solve_linear_sum_assignment(t(distance_matrix))
  }

  matched_distances <- distance_matrix[cbind(matched_rows, matched_cols)]

  list(rows = matched_rows, cols = matched_cols, distances = matched_distances)
}

build_comparison_data <- function(set_a, set_b) {
  comparison_label <- paste(set_a$label, "vs", set_b$label)
  distance_matrix <- euclidean_distance_matrix(set_a$matrix, set_b$matrix)
  matches <- match_centroids_hungarian(distance_matrix)
  match_order <- order(matches$rows)
  ordered_rows <- matches$rows[match_order]
  ordered_cols <- matches$cols[match_order]
  ordered_distances <- matches$distances[match_order]
  pair_count <- length(ordered_rows)

  aligned_distance_matrix <- distance_matrix[ordered_rows, ordered_cols, drop = FALSE]
  aligned_a <- set_a$matrix[ordered_rows, , drop = FALSE]
  aligned_b <- set_b$matrix[ordered_cols, , drop = FALSE]
  abs_diff_matrix <- abs(aligned_a - aligned_b)

  heatmap_data <- data.frame(
    comparison = comparison_label,
    reference_rank = as.vector(row(aligned_distance_matrix)),
    comparison_rank = as.vector(col(aligned_distance_matrix)),
    distance = as.vector(aligned_distance_matrix)
  )

  ecdf_data <- data.frame(
    comparison = comparison_label,
    match_rank = seq_len(pair_count),
    distance = ordered_distances,
    stringsAsFactors = FALSE
  )

  absdiff_data <- data.frame(
    comparison = comparison_label,
    match_rank = as.vector(row(abs_diff_matrix)),
    dimension = as.vector(col(abs_diff_matrix)),
    abs_difference = as.vector(abs_diff_matrix)
  )

  list(
    heatmap = heatmap_data,
    ecdf = ecdf_data,
    absdiff = absdiff_data
  )
}

args <- commandArgs(trailingOnly = TRUE)

perl_path <- NULL
r_path <- NULL
pure_path <- NULL
output_path <- NULL
density_output_path <- NULL
violin_output_path <- NULL
match_heatmap_output_path <- NULL
match_ecdf_output_path <- NULL
absdiff_output_path <- NULL
width <- 12
height <- 10
positional_args <- character()

for (arg in args) {
  if (arg %in% c("-h", "--help")) {
    usage()
  } else if (startsWith(arg, "--perl=")) {
    perl_path <- sub("^--perl=", "", arg)
  } else if (startsWith(arg, "--r=")) {
    r_path <- sub("^--r=", "", arg)
  } else if (startsWith(arg, "--pure=")) {
    pure_path <- sub("^--pure=", "", arg)
  } else if (startsWith(arg, "--output=")) {
    output_path <- sub("^--output=", "", arg)
  } else if (startsWith(arg, "--density-output=")) {
    density_output_path <- sub("^--density-output=", "", arg)
  } else if (startsWith(arg, "--violin-output=")) {
    violin_output_path <- sub("^--violin-output=", "", arg)
  } else if (startsWith(arg, "--match-heatmap-output=")) {
    match_heatmap_output_path <- sub("^--match-heatmap-output=", "", arg)
  } else if (startsWith(arg, "--match-ecdf-output=")) {
    match_ecdf_output_path <- sub("^--match-ecdf-output=", "", arg)
  } else if (startsWith(arg, "--absdiff-output=")) {
    absdiff_output_path <- sub("^--absdiff-output=", "", arg)
  } else if (startsWith(arg, "--width=")) {
    width <- as.numeric(sub("^--width=", "", arg))
  } else if (startsWith(arg, "--height=")) {
    height <- as.numeric(sub("^--height=", "", arg))
  } else {
    positional_args <- c(positional_args, arg)
  }
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  usage("ggplot2 is required; install it with install.packages('ggplot2')")
}

if (length(positional_args) == 3L) {
  perl_path <- positional_args[[1]]
  r_path <- positional_args[[2]]
  pure_path <- positional_args[[3]]
  base_name <- strip_extension(basename(perl_path))
} else if (length(positional_args) <= 1L) {
  base_name <- if (length(positional_args) == 1L) positional_args[[1]] else "vector_db"
  perl_path <- if (!is.null(perl_path)) perl_path else paste0(base_name, "_centroids_perl.csv")
  r_path <- if (!is.null(r_path)) r_path else paste0(base_name, "_centroids_r.csv")
  pure_path <- if (!is.null(pure_path)) pure_path else resolve_pure_path(base_name)
} else {
  usage("Provide either zero/one positional base-name argument or exactly three positional CSV paths")
}

if (is.null(pure_path) || !nzchar(pure_path)) {
  usage("Could not infer the pure-R centroid CSV path; pass it explicitly with --pure=<path>")
}

if (is.null(output_path)) {
  output_base <- if (exists("base_name") && !is.null(base_name) && nzchar(base_name)) base_name else "centroids"
  output_path <- paste0(output_base, "_centroid_coordinates.png")
}

if (is.null(density_output_path)) {
  output_base <- if (exists("base_name") && !is.null(base_name) && nzchar(base_name)) base_name else "centroids"
  density_output_path <- paste0(output_base, "_centroid_coordinate_density.png")
}

if (is.null(violin_output_path)) {
  output_base <- if (exists("base_name") && !is.null(base_name) && nzchar(base_name)) base_name else "centroids"
  violin_output_path <- paste0(output_base, "_centroid_coordinate_violin.png")
}

if (is.null(match_heatmap_output_path)) {
  output_base <- if (exists("base_name") && !is.null(base_name) && nzchar(base_name)) base_name else "centroids"
  match_heatmap_output_path <- paste0(output_base, "_matched_centroid_distance_heatmap.png")
}

if (is.null(match_ecdf_output_path)) {
  output_base <- if (exists("base_name") && !is.null(base_name) && nzchar(base_name)) base_name else "centroids"
  match_ecdf_output_path <- paste0(output_base, "_matched_centroid_distance_ecdf.png")
}

if (is.null(absdiff_output_path)) {
  output_base <- if (exists("base_name") && !is.null(base_name) && nzchar(base_name)) base_name else "centroids"
  absdiff_output_path <- paste0(output_base, "_matched_centroid_absdiff_heatmap.png")
}

if (!is.finite(width) || width <= 0) {
  usage("width must be a positive number")
}

if (!is.finite(height) || height <= 0) {
  usage("height must be a positive number")
}

plot_data <- rbind(
  read_centroid_csv(perl_path, "Perl"),
  read_centroid_csv(r_path, "R"),
  read_centroid_csv(pure_path, "R pure")
)

centroid_sets <- c(
  read_centroid_sets(perl_path, "Perl"),
  read_centroid_sets(r_path, "R"),
  read_centroid_sets(pure_path, "R pure")
)

comparison_indices <- combn(seq_along(centroid_sets), 2, simplify = FALSE)
comparison_data <- lapply(comparison_indices, function(index_pair) {
  build_comparison_data(centroid_sets[[index_pair[[1]]]], centroid_sets[[index_pair[[2]]]])
})

match_heatmap_data <- do.call(rbind, lapply(comparison_data, `[[`, "heatmap"))
match_ecdf_data <- do.call(rbind, lapply(comparison_data, `[[`, "ecdf"))
absdiff_heatmap_data <- do.call(rbind, lapply(comparison_data, `[[`, "absdiff"))

plot_data$language <- factor(plot_data$language, levels = c("Perl", "R", "R pure"))
plot_data$method <- factor(plot_data$method, levels = c("full", "batch"))
plot_data$source <- factor(plot_data$language, levels = c("Perl", "R", "R pure"))
plot_data$source_method <- interaction(plot_data$source, plot_data$method, sep = " | ", lex.order = TRUE)

dimension_breaks <- sort(unique(plot_data$dimension))

plot <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = dimension, y = coordinate, group = centroid_id)) +
  ggplot2::geom_point(alpha = 0.55, size = 0.5) +
  ggplot2::facet_grid(language ~ method) +
  ggplot2::scale_x_continuous(breaks = dimension_breaks) +
  ggplot2::labs(
    title = "Centroid Coordinate Profiles",
    x = "Centroid dimension",
    y = "Coordinate value"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  )

density_plot <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = coordinate, color = source, linetype = method)
) +
  ggplot2::geom_density(linewidth = 0.7, adjust = 1.0) +
  ggplot2::facet_wrap(~ dimension, scales = "free", ncol = 4) +
  ggplot2::labs(
    title = "Centroid Coordinate Density by Dimension",
    x = "Coordinate value",
    y = "Density",
    color = "Language",
    linetype = "Method"
  ) +
  ggplot2::scale_color_manual(
    values = c("Perl" = "#1b9e77", "R" = "#d95f02", "R pure" = "#7570b3")
  ) +
  ggplot2::scale_linetype_manual(
    values = c("full" = "solid", "batch" = "22")
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )

violin_plot <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = source, y = coordinate, color = source, linetype = method)
) +
  ggplot2::geom_violin(
    ggplot2::aes(group = source_method),
    fill = NA,
    linewidth = 0.6,
    position = ggplot2::position_dodge(width = 0.75),
    trim = FALSE
  ) +
  ggplot2::facet_wrap(~ dimension, scales = "free", ncol = 4) +
  ggplot2::labs(
    title = "Centroid Coordinate Distribution by Dimension",
    x = "Language",
    y = "Coordinate value",
    color = "Language",
    linetype = "Method"
  ) +
  ggplot2::scale_color_manual(
    values = c("Perl" = "#1b9e77", "R" = "#d95f02", "R pure" = "#7570b3")
  ) +
  ggplot2::scale_linetype_manual(
    values = c("full" = "solid", "batch" = "22")
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )

match_heatmap_plot <- ggplot2::ggplot(
  match_heatmap_data,
  ggplot2::aes(x = comparison_rank, y = reference_rank, fill = distance)
) +
  ggplot2::geom_tile() +
  ggplot2::facet_wrap(~ comparison, scales = "free") +
  ggplot2::scale_fill_viridis_c(option = "C") +
  ggplot2::labs(
    title = "Matched Centroid Distance Heatmaps",
    x = "Matched centroid rank in comparison set",
    y = "Matched centroid rank in reference set",
    fill = "Distance"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  )

match_ecdf_plot <- ggplot2::ggplot(
  match_ecdf_data,
  ggplot2::aes(x = distance, color = comparison)
) +
  ggplot2::stat_ecdf(linewidth = 0.8) +
  ggplot2::labs(
    title = "ECDF of Matched Centroid Distances",
    x = "Matched centroid Euclidean distance",
    y = "ECDF",
    color = "Comparison"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom"
  )

absdiff_heatmap_plot <- ggplot2::ggplot(
  absdiff_heatmap_data,
  ggplot2::aes(x = dimension, y = match_rank, fill = abs_difference)
) +
  ggplot2::geom_tile() +
  ggplot2::facet_wrap(~ comparison, scales = "free_y") +
  ggplot2::scale_x_continuous(breaks = dimension_breaks) +
  ggplot2::scale_fill_viridis_c(option = "B") +
  ggplot2::labs(
    title = "Matched Centroid Per-Coordinate Absolute Differences",
    x = "Coordinate number",
    y = "Matched centroid rank",
    fill = "Absolute difference"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  )

ggplot2::ggsave(output_path, plot = plot, width = width, height = height, dpi = 150)
ggplot2::ggsave(density_output_path, plot = density_plot, width = width, height = height, dpi = 150)
ggplot2::ggsave(violin_output_path, plot = violin_plot, width = width, height = height, dpi = 150)
ggplot2::ggsave(match_heatmap_output_path, plot = match_heatmap_plot, width = width, height = height, dpi = 150)
ggplot2::ggsave(match_ecdf_output_path, plot = match_ecdf_plot, width = width, height = height, dpi = 150)
ggplot2::ggsave(absdiff_output_path, plot = absdiff_heatmap_plot, width = width, height = height, dpi = 150)

cat(sprintf("Perl centroids:   %s\n", perl_path))
cat(sprintf("R centroids:      %s\n", r_path))
cat(sprintf("R pure centroids: %s\n", pure_path))
cat(sprintf("Wrote plot to %s\n", output_path))
cat(sprintf("Wrote density plot to %s\n", density_output_path))
cat(sprintf("Wrote violin plot to %s\n", violin_output_path))
cat(sprintf("Wrote matched distance heatmap to %s\n", match_heatmap_output_path))
cat(sprintf("Wrote matched distance ECDF to %s\n", match_ecdf_output_path))
cat(sprintf("Wrote matched abs-diff heatmap to %s\n", absdiff_output_path))