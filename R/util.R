`%||%` <- function(x, y) {
  if (is.null(x)) {
    y
  } else {
    x
  }
}

report_progress <- function(..., verbose) {
  if (verbose) {
    message(format(Sys.time(), "%T"), " ", ...)
    utils::flush.console()
  }
}

# Halve before adding so the midpoint stays finite even at extreme offsets.
center_input_columns <- function(X) {
  for (j in seq_len(ncol(X))) {
    x <- X[, j]
    X[, j] <- x - (min(x) / 2 + max(x) / 2)
  }
  X
}

# convert data frame to matrix using numeric columns
prepare_input_matrix <- function(X) {
  if (is.data.frame(X)) {
    numeric_cols <- vapply(X, is.numeric, logical(1))
    if (!any(numeric_cols)) {
      stop("X must contain at least one numeric column", call. = FALSE)
    }
    m <- as.matrix(X[, numeric_cols, drop = FALSE])
  } else if (is.matrix(X)) {
    m <- X
  } else {
    stop("X must be a matrix or data frame", call. = FALSE)
  }
  if (!is.numeric(m)) {
    stop("X must contain numeric values", call. = FALSE)
  }
  if (is.object(m)) {
    m <- unclass(m)
  }
  storage.mode(m) <- "double"
  m
}

check_input_matrix <- function(X) {
  if (!all(is.finite(X))) {
    stop("X must contain only finite numeric values", call. = FALSE)
  }
  if (nrow(X) < 2) {
    stop("X must contain at least two observations", call. = FALSE)
  }
  # A dgCMatrix needs one more column pointer than observations.
  if (nrow(X) >= .Machine$integer.max) {
    stop("Too many observations for a dgCMatrix", call. = FALSE)
  }
  if (ncol(X) < 1) {
    stop("X must contain at least one column", call. = FALSE)
  }
}

validate_arguments <- function(
  X,
  n_neighbors,
  ndim,
  spectral_dim,
  nn_method,
  eig_method,
  eig_k,
  output,
  include_B,
  include_nn,
  include_self,
  normalize,
  n_threads,
  n_assembly_threads,
  verbose
) {
  check_input_matrix(X)
  ndim <- check_whole_number(ndim, "ndim", min = 1)
  spectral_dim <- check_whole_number(spectral_dim, "spectral_dim", min = 1)
  if (spectral_dim < ndim) {
    stop("spectral_dim must be at least ndim", call. = FALSE)
  }
  if (spectral_dim > ndim && !identical(output, "result")) {
    stop(
      "spectral_dim can exceed ndim only when output = \"result\"",
      call. = FALSE
    )
  }
  n_assembly_threads <- check_whole_number(
    n_assembly_threads,
    "n_assembly_threads",
    min = 1
  )
  normalize <- check_scalar_logical(normalize, "normalize")
  include_B <- check_scalar_logical(include_B, "include_B")
  include_nn <- check_scalar_logical(include_nn, "include_nn")
  verbose <- check_scalar_logical(verbose, "verbose")

  eig_method <- check_choice(
    eig_method,
    c(names(eigen_method_controls), "eigen"),
    "eig_method"
  )
  if (eig_method == "eigen") {
    eig_method <- "eig"
  }

  if (ndim >= nrow(X)) {
    stop("ndim must be less than the number of observations", call. = FALSE)
  }
  if (spectral_dim > ndim && spectral_dim >= nrow(X) - 2L) {
    stop(
      "spectral_dim must be at most nrow(X) - 3 so eigenanalysis has a ",
      "spare boundary mode",
      call. = FALSE
    )
  }
  eig_k <- validate_spectral_eig_k(
    eig_k = eig_k,
    ndim = ndim,
    spectral_dim = spectral_dim,
    n = nrow(X)
  )

  neighbors <- validate_neighborhood(
    nrow(X),
    n_neighbors,
    ndim,
    nn_method,
    include_self,
    n_threads
  )
  c(
    neighbors,
    list(
      ndim = ndim,
      spectral_dim = spectral_dim,
      eig_method = eig_method,
      eig_k = eig_k,
      output = output,
      include_B = include_B,
      include_nn = include_nn,
      normalize = normalize,
      n_assembly_threads = n_assembly_threads,
      verbose = verbose
    )
  )
}

validate_neighborhood <- function(
  n,
  n_neighbors,
  ndim,
  nn_method,
  include_self,
  n_threads
) {
  if (!is.null(n_neighbors)) {
    n_neighbors <- check_whole_number(n_neighbors, "n_neighbors", min = 1)
  }
  n_threads <- check_whole_number(n_threads, "n_threads", min = 0)
  include_self <- check_scalar_logical(include_self, "include_self")
  neighbors <- resolve_neighbor_input(nn_method, n, include_self)
  nn_idx <- neighbors$nn_idx
  self_column <- as.integer(!include_self)
  max_neighbors <- n - self_column
  if (is.null(nn_idx)) {
    n_neighbors <- n_neighbors %||% min(15L, max_neighbors)
  } else {
    width <- ncol(nn_idx) - self_column
    if (!is.null(n_neighbors) && n_neighbors != width) {
      stop(
        "Precomputed neighborhood size must match n_neighbors and include_self",
        call. = FALSE
      )
    }
    n_neighbors <- width
  }

  validate_neighbor_count(n_neighbors, ndim, max_neighbors)

  list(
    n_neighbors = n_neighbors,
    nn_idx = nn_idx,
    nn_method = neighbors$nn_method,
    include_self = include_self,
    n_threads = n_threads
  )
}

validate_neighbor_count <- function(n_neighbors, ndim, max_neighbors) {
  if (n_neighbors < ndim + 2) {
    stop(
      "n_neighbors must be at least ndim + 2 to leave at least one local ",
      "residual direction beyond the constant and tangent subspaces",
      call. = FALSE
    )
  }

  if (n_neighbors > max_neighbors) {
    stop(
      "n_neighbors is too large for the number of observations",
      call. = FALSE
    )
  }

  invisible(n_neighbors)
}

check_whole_number <- function(x, name, min = 0) {
  if (
    !is.numeric(x) ||
      length(x) != 1 ||
      is.na(x) ||
      !is.finite(x) ||
      x < min ||
      x != floor(x) ||
      x > .Machine$integer.max
  ) {
    stop(name, " must be a whole number >= ", min, call. = FALSE)
  }
  as.integer(x)
}

check_scalar_logical <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop(name, " must be TRUE or FALSE", call. = FALSE)
  }
  x
}

check_choice <- function(x, choices, name) {
  if (!is.character(x) || length(x) != 1 || is.na(x)) {
    stop(
      name,
      " must be one of: ",
      paste(choices, collapse = ", "),
      call. = FALSE
    )
  }
  x <- tolower(x)
  if (!x %in% choices) {
    stop(
      name,
      " must be one of: ",
      paste(choices, collapse = ", "),
      call. = FALSE
    )
  }
  x
}

# Replace each field as a whole, including list-valued fields. NULL removes it.
merge_named_lists <- function(base, overrides) {
  for (name in names(overrides)) {
    base[[name]] <- overrides[[name]]
  }
  base
}
