assemble_alignment_matrix <- function(
  X,
  nn_idx,
  ndim,
  include_self,
  n_assembly_threads = 1L,
  verbose = FALSE
) {
  n <- nrow(X)
  weight_idx <- effective_weight_indices(nn_idx, include_self)
  k <- ncol(weight_idx)

  if (verbose) {
    report_progress(
      "Computing local weights and assembling sparse matrix",
      verbose = verbose
    )
  }
  transposed_neighbor_indices <- t(weight_idx)
  components <- if (n_assembly_threads == 1L) {
    assemble_local_weights(X, transposed_neighbor_indices, k, ndim)
  } else {
    assemble_local_weights_parallel(
      X,
      transposed_neighbor_indices,
      n_neighbors = k,
      ndim = ndim,
      requested_threads = n_assembly_threads
    )
  }
  components <- merge_named_lists(
    components,
    compute_effective_components_cpp(
      transposed_neighbor_indices,
      n_obs = as.integer(n),
      n_neighbors = as.integer(k)
    )
  )
  diagnostics <- extract_assembly_diagnostics(components)
  log_assembly_diagnostics(diagnostics, verbose)
  B <- components_to_dgCMatrix(components, n)

  list(
    B = B,
    rank_deficient_count = components$rank_deficient_count,
    min_local_rank = components$min_local_rank,
    diagnostics = diagnostics
  )
}

effective_weight_indices <- function(nn_idx, include_self) {
  if (include_self) {
    nn_idx
  } else {
    nn_idx[, -1L, drop = FALSE]
  }
}

extract_assembly_diagnostics <- function(components) {
  fields <- c(
    "assembly_route",
    "component_count",
    "component_sizes",
    "component_membership",
    "requested_assembly_threads",
    "effective_assembly_threads"
  )
  components[intersect(fields, names(components))]
}

log_assembly_diagnostics <- function(diagnostics, verbose) {
  if (!verbose) {
    return(invisible(NULL))
  }

  report_progress(
    "LTSA assembly route: ",
    diagnostics$assembly_route,
    "; assembly workers requested/active: ",
    diagnostics$requested_assembly_threads,
    "/",
    diagnostics$effective_assembly_threads,
    verbose = verbose
  )
  invisible(NULL)
}

components_to_dgCMatrix <- function(components, n) {
  methods::new(
    "dgCMatrix",
    i = components$i,
    p = components$p,
    x = components$x,
    Dim = as.integer(c(n, n))
  )
}
