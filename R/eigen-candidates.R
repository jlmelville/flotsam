# Eigensolver backends return candidate vectors for the final Rayleigh-Ritz
# selection step, plus compact backend metadata for diagnostics.
new_eigen_candidates <- function(
  vectors,
  backend,
  lambda_max,
  nconv = NA_integer_,
  niter = NA_integer_,
  nops = NA_integer_,
  mprod = NA_integer_,
  convergence_known = FALSE
) {
  list(
    vectors = as.matrix(vectors),
    backend = backend,
    lambda_max = lambda_max,
    nconv = nconv,
    niter = niter,
    nops = nops,
    mprod = mprod,
    convergence_known = convergence_known
  )
}

# Automatic selection preserves the dense threshold policy while keeping an
# explicit RSpectra request literal.
auto_candidate_provider <- function(
  B,
  eig_k,
  verbose = FALSE,
  dense_n = 100L,
  dense_fraction = 0.5
) {
  n <- ncol(B)

  if (
    use_dense_eigensolver(
      n,
      eig_k,
      dense_n = dense_n,
      dense_fraction = dense_fraction
    )
  ) {
    report_progress("Using dense eigenvalue decomposition", verbose = verbose)
    return(dense_candidate_provider(B, eig_k))
  }

  report_progress("Calling rspectra", verbose = verbose)
  rspectra_candidate_provider(
    B = B,
    eig_k = eig_k,
    verbose = verbose
  )
}

# Both RSpectra modes score the candidates on the original operator.
rspectra_candidate_provider <- function(
  B,
  eig_k,
  ...,
  verbose = FALSE,
  shift_eps = 1e-6,
  shift_invert = FALSE
) {
  varargs <- list(...)
  report_progress("Finding largest eigenvalue", verbose = verbose)
  lambda_max <- rspectra_lambda_max_probe(B, varargs)
  opts <- merge_named_lists(rspectra_options(eig_k, ncol(B)), varargs)
  if (shift_invert) {
    # Target the modes nearest zero without factorizing the singular B itself.
    report_progress("Solving with shift-invert", verbose = verbose)
    res <- RSpectra::eigs_sym(
      B,
      k = eig_k,
      which = "LM",
      sigma = -1e-8 * lambda_max,
      opts = opts
    )
  } else {
    shift <- lambda_max + shift_margin(lambda_max, shift_eps)
    shifted_operator <- shift_for_smallest(B, shift)
    report_progress("Decomposing shifted matrix", verbose = verbose)
    res <- RSpectra::eigs_sym(
      shifted_operator,
      k = eig_k,
      which = "LA",
      opts = opts
    )
  }

  nconv <- res$nconv %||% NA_integer_
  if (!is.na(nconv) && nconv < eig_k) {
    stop(
      "RSpectra failed to converge enough LTSA candidate vectors: ",
      nconv,
      " / ",
      eig_k,
      call. = FALSE
    )
  }
  scored_candidates <- sort_and_score_candidates(
    B = B,
    vectors = res$vectors,
    eig_k = eig_k,
    backend = "RSpectra"
  )
  report_progress(
    "RSpectra converged ",
    ifelse(is.na(nconv), eig_k, nconv),
    " / ",
    eig_k,
    " LTSA candidate vectors; max scaled residual = ",
    candidate_residual_summary(B, scored_candidates, lambda_max),
    verbose = verbose
  )

  new_eigen_candidates(
    vectors = scored_candidates$vectors,
    backend = "rspectra",
    lambda_max = lambda_max,
    nconv = nconv,
    niter = res$niter %||% NA_integer_,
    nops = res$nops %||% NA_integer_,
    convergence_known = TRUE
  )
}

sort_and_score_candidates <- function(
  B,
  vectors,
  eig_k,
  backend
) {
  if (is.null(vectors) || ncol(vectors) < eig_k) {
    stop(
      backend,
      " returned fewer LTSA candidate vectors than requested",
      call. = FALSE
    )
  }

  vectors <- as.matrix(vectors[, seq_len(eig_k), drop = FALSE])
  values <- rayleigh_values(B, vectors)
  ord <- order(values)
  list(vectors = vectors[, ord, drop = FALSE], values = values[ord])
}

# report_progress evaluates this argument only in verbose mode.
candidate_residual_summary <- function(B, scored, lambda_max) {
  residuals <- ritz_residuals(B, scored$vectors, scored$values, lambda_max)
  signif(max(residuals$scaled_residuals), 4)
}

# Shifted solves are re-valued against the original LTSA matrix before their
# candidate vectors reach common selection. Final selection uses B.
new_shifted_candidates <- function(
  B,
  vectors,
  eig_k,
  backend,
  lambda_max,
  niter = NA_integer_,
  mprod = NA_integer_,
  verbose = FALSE
) {
  scored_candidates <- sort_and_score_candidates(
    B = B,
    vectors = vectors,
    eig_k = eig_k,
    backend = backend
  )
  report_progress(
    backend,
    " returned ",
    eig_k,
    " LTSA candidate vectors; max scaled residual = ",
    candidate_residual_summary(B, scored_candidates, lambda_max),
    verbose = verbose
  )

  new_eigen_candidates(
    vectors = scored_candidates$vectors,
    backend = backend,
    lambda_max = lambda_max,
    niter = niter,
    mprod = mprod
  )
}

# irlba candidate provider. It solves the shifted problem by requesting right
# singular vectors, then all final ordering is recomputed by Rayleigh values of
# the original LTSA matrix.
irlba_candidate_provider <- function(
  B,
  eig_k,
  ...,
  verbose = FALSE,
  shift_eps = 1e-6
) {
  varargs <- list(...)

  report_progress("Finding largest eigenvalue", verbose = verbose)
  lambda_max <- validate_backend_lambda_max(
    irlba::irlba(B, nv = 1L, nu = 0L)$d,
    B,
    backend = "irlba"
  )
  shift <- lambda_max + shift_margin(lambda_max, shift_eps)
  shifted_operator <- shift_for_smallest(B, shift)

  report_progress("Decomposing shifted matrix", verbose = verbose)
  args <- merge_named_lists(
    list(
      A = shifted_operator,
      nv = eig_k,
      nu = 0L
    ),
    varargs
  )
  res <- do.call(irlba::irlba, args)

  new_shifted_candidates(
    B = B,
    vectors = res$v,
    eig_k = eig_k,
    backend = "irlba",
    lambda_max = lambda_max,
    niter = res$iter %||% NA_integer_,
    mprod = res$mprod %||% NA_integer_,
    verbose = verbose
  )
}

# svdr candidate provider. Like irlba, this produces a candidate subspace only;
# the common Rayleigh-Ritz selector decides which nonconstant directions to
# return.
svdr_candidate_provider <- function(
  B,
  eig_k,
  ...,
  verbose = FALSE,
  shift_eps = 1e-6
) {
  varargs <- list(...)

  report_progress("Finding largest eigenvalue", verbose = verbose)
  lambda_max <- validate_backend_lambda_max(
    irlba::svdr(B, k = 1L)$d,
    B,
    backend = "svdr"
  )
  shift <- lambda_max + shift_margin(lambda_max, shift_eps)
  shifted_operator <- shift_for_smallest(B, shift)

  report_progress("Decomposing shifted matrix", verbose = verbose)
  args <- merge_named_lists(
    list(
      x = shifted_operator,
      k = eig_k
    ),
    varargs
  )
  res <- do.call(irlba::svdr, args)

  new_shifted_candidates(
    B = B,
    vectors = res$v,
    eig_k = eig_k,
    backend = "svdr",
    lambda_max = lambda_max,
    mprod = res$mprod %||% NA_integer_,
    verbose = verbose
  )
}

# Dense path for automatic selection and explicit dense requests.
dense_candidate_provider <- function(B, eig_k, verbose = FALSE) {
  dense <- as.matrix(B)
  eig <- eigen(dense, symmetric = TRUE)
  take <- order(eig$values)[seq_len(eig_k)]
  vectors <- eig$vectors[, take, drop = FALSE]
  lambda_max <- max(eig$values)

  new_eigen_candidates(
    vectors = vectors,
    backend = "dense_eigen",
    lambda_max = lambda_max,
    nconv = eig_k,
    convergence_known = TRUE
  )
}
