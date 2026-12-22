resolve_neighbor_input <- function(nn_method, n_obs, include_self) {
  sparse <- methods::is(nn_method, "sparseMatrix")
  if (sparse) {
    nn_idx <- sparse_neighbor_indices(nn_method)
  } else if (is.matrix(nn_method)) {
    nn_idx <- nn_method
  } else if (is.list(nn_method) && is.matrix(nn_method$idx)) {
    nn_idx <- nn_method$idx
  } else {
    method <- check_choice(nn_method, c("exact", "nnd"), "nn_method")
    return(list(nn_method = method, nn_idx = NULL))
  }

  if (!sparse && !is.numeric(nn_idx)) {
    stop(
      "Precomputed nearest-neighbor graph must be a numeric matrix",
      call. = FALSE
    )
  }
  # Check the same values that will be transposed for native assembly.
  if (is.object(nn_idx)) {
    nn_idx <- unclass(nn_idx)
  }
  if (nrow(nn_idx) != n_obs) {
    stop(
      "Precomputed nearest-neighbor graph must have one row per observation in X",
      call. = FALSE
    )
  }
  # Sparse conversion already produced unique in-range indices with self first.
  if (!sparse) {
    validate_neighbor_indices(nn_idx, n_obs, include_self)
  }
  storage.mode(nn_idx) <- "integer"
  list(nn_method = NULL, nn_idx = nn_idx)
}

validate_neighbor_indices <- function(nn_idx, n_obs, include_self) {
  if (ncol(nn_idx) < 1L) {
    stop(
      "Precomputed nearest-neighbor graph must have at least one column",
      call. = FALSE
    )
  }
  if (!all(is.finite(nn_idx))) {
    stop(
      "Precomputed nearest-neighbor graph must contain only finite whole-number indices",
      call. = FALSE
    )
  }
  if (!is.integer(nn_idx) && any(nn_idx != floor(nn_idx))) {
    stop(
      "Precomputed nearest-neighbor graph must contain only whole-number indices",
      call. = FALSE
    )
  }
  if (any(nn_idx < 1 | nn_idx > n_obs)) {
    stop(
      "Precomputed nearest-neighbor graph indices must be between 1 and nrow(X)",
      call. = FALSE
    )
  }

  for (i in seq_len(n_obs)) {
    idx <- nn_idx[i, ]
    if (anyDuplicated(idx)) {
      stop(
        "Precomputed nearest-neighbor graph row ",
        i,
        " contains duplicate indices",
        call. = FALSE
      )
    }
    if (include_self && !any(idx == i)) {
      stop(
        "Each precomputed nearest-neighbor graph row must contain its own row ",
        "index when include_self is TRUE (row ",
        i,
        ")",
        call. = FALSE
      )
    }
  }
  if (!include_self && !all(nn_idx[, 1L] == seq_len(n_obs))) {
    stop(
      "The first column of the precomputed nearest-neighbor graph must ",
      "contain row self indices when include_self is FALSE",
      call. = FALSE
    )
  }
}

# Based on the implementation proposed by David Oliver in #26.
sparse_neighbor_indices <- function(graph) {
  if (nrow(graph) != ncol(graph)) {
    stop("Sparse nearest-neighbor graph must be square", call. = FALSE)
  }

  # Combine duplicate triplet entries first: their values may cancel to zero.
  graph <- methods::as(graph, "CsparseMatrix")
  if (anyNA(graph) || any(is.infinite(graph))) {
    stop(
      "Sparse nearest-neighbor graph must contain only finite values",
      call. = FALSE
    )
  }

  # Include entries implied by symmetric or triangular storage without densifying.
  support <- methods::as(graph != 0, "generalMatrix")
  indices <- which(support, arr.ind = TRUE)
  indices <- indices[indices[, 1L] != indices[, 2L], , drop = FALSE]
  counts <- tabulate(indices[, 1L], nbins = nrow(graph))
  if (length(unique(counts)) > 1L) {
    stop(
      "Sparse nearest-neighbor graph must have the same number of nonzero ",
      "off-diagonal entries in every row",
      call. = FALSE
    )
  }

  nn_idx <- matrix(
    indices[order(indices[, 1L]), 2L],
    nrow = nrow(graph),
    byrow = TRUE
  )
  # Keep each row's own index first; assembly drops it when include_self is FALSE.
  cbind(seq_len(nrow(graph)), nn_idx)
}

# rnndescent works in single precision. Subtract the midpoint before conversion
# and leave headroom for squared distances without changing relative scales.
condition_search_input <- function(X) {
  X <- center_input_columns(X)
  radius <- max(-min(X), max(X))
  if (radius > 0 && (radius < 2^-32 || radius > 2^32)) {
    X <- X / radius
  }
  X
}

prepare_neighbors <- function(
  X,
  n_neighbors,
  nn_method,
  nn_idx,
  include_self,
  n_threads,
  verbose = FALSE
) {
  if (!is.null(nn_idx)) {
    report_progress(
      "Using precomputed nearest-neighbor graph with k = ",
      n_neighbors,
      verbose = verbose
    )
    if (n_threads != 1L) {
      report_progress(
        "Ignoring n_threads = ",
        n_threads,
        " because precomputed nearest-neighbor graph was supplied",
        verbose = verbose
      )
    }
    return(list(
      nn_idx = nn_idx,
      n_neighbors = n_neighbors,
      source = "precomputed",
      elapsed = NA_real_
    ))
  }

  nn_fun <- switch(
    nn_method,
    exact = rnndescent::brute_force_knn,
    nnd = rnndescent::nnd_knn
  )
  report_progress(
    "Finding nearest neighbors with method '",
    nn_method,
    "' using n_threads = ",
    n_threads,
    verbose = verbose
  )
  nn_args <- list(
    data = condition_search_input(X),
    k = as.integer(min(as.double(n_neighbors) + 1, nrow(X))),
    n_threads = n_threads,
    verbose = FALSE
  )
  start <- proc.time()[["elapsed"]]
  nn <- do.call(nn_fun, nn_args)
  elapsed <- proc.time()[["elapsed"]] - start
  if (
    !identical(nrow(nn$idx), nrow(X)) || !identical(dim(nn$idx), dim(nn$dist))
  ) {
    stop("Computed nearest-neighbor dimensions do not match X", call. = FALSE)
  }
  nn_idx <- canonicalize_computed_neighbors(
    nn_idx = nn$idx,
    nn_dist = nn$dist,
    n_neighbors = n_neighbors,
    include_self = include_self
  )

  list(
    nn_idx = nn_idx,
    n_neighbors = n_neighbors,
    source = nn_method,
    elapsed = elapsed
  )
}

canonicalize_computed_neighbors <- function(
  nn_idx,
  nn_dist,
  n_neighbors,
  include_self
) {
  n_obs <- nrow(nn_idx)
  nonself_count <- if (include_self) n_neighbors - 1L else n_neighbors
  row_width <- if (include_self) n_neighbors else n_neighbors + 1L
  canonical_idx <- matrix(NA_integer_, nrow = n_obs, ncol = row_width)

  for (row in seq_len(n_obs)) {
    idx <- nn_idx[row, ]
    distance <- nn_dist[row, ]
    if (anyNA(idx) || any(idx < 1L | idx > n_obs)) {
      stop(
        "Computed nearest-neighbor row ",
        row,
        " contains a missing or out-of-range index",
        call. = FALSE
      )
    }
    if (any(!is.finite(distance))) {
      stop(
        "Computed nearest-neighbor row ",
        row,
        " contains a non-finite distance",
        call. = FALSE
      )
    }
    if (
      idx[1L] == row &&
        length(idx) >= row_width &&
        !anyDuplicated(idx) &&
        !is.unsorted(distance, strictly = TRUE)
    ) {
      canonical_idx[row, ] <- idx[seq_len(row_width)]
      next
    }
    nonself_idx <- idx[order(distance, idx)]
    nonself_idx <- unique(nonself_idx[nonself_idx != row])

    if (length(nonself_idx) < nonself_count) {
      stop(
        "Computed nearest-neighbor row ",
        row,
        " cannot provide ",
        nonself_count,
        " unique nonself indices",
        call. = FALSE
      )
    }

    canonical_idx[row, ] <- c(row, nonself_idx[seq_len(nonself_count)])
  }

  storage.mode(canonical_idx) <- "integer"
  canonical_idx
}
