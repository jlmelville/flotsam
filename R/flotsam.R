#' Local Tangent Space Alignment
#'
#' Apply the Local Tangent Space Alignment (LTSA) method (Zhang and Zha, 2004)
#' for dimensionality reduction.
#'
#' @details
#' `ltsa()` builds a symmetric positive-semidefinite LTSA alignment operator
#' `B` from local neighborhoods and returns its lowest nonconstant embedding
#' vectors. The constant vector is a known null direction of `B`, although the
#' nullspace can contain other directions.
#'
#' With `output = "result"`, `eigen$status` and `eigen$messages` report solve
#' problems. If `eigen$diagnostics$near_zero_block_truncated` is `TRUE`, the
#' requested dimensions cut through an observed near-zero eigenspace, so
#' individual coordinates may not be identifiable. With `output = "result"`,
#' set `spectral_dim` above `ndim` to retain more modes from the same operator
#' for subspace-based inspection. Increasing `ndim` instead changes the local
#' tangent dimension and rebuilds the operator.
#'
#' A positive `assembly$rank_deficient_count` means some neighborhoods
#' support fewer than `ndim` directions. `assembly$min_local_rank` reports
#' the smallest retained rank, capped at `ndim`. When the feature count
#' exceeds `n_neighbors`, local PCA uses a Gram matrix. Its eigenvalues
#' are squared singular values, so weak directions that a direct SVD
#' resolves can fall below the numerical rank threshold.
#' If `assembly$component_count` exceeds one, use
#' `assembly$component_sizes` and `assembly$component_membership` to reconnect
#' the effective-neighborhood graph or analyze its components separately.
#'
#' @section Checking a fit:
#' With `output = "embedding"`, a warning returns coordinates and an invalid
#' solve stops. With `output = "result"`, check `eigen$status` before using
#' the coordinates. An `"invalid"` result includes them for inspection only.
#' If the solver fails to return enough candidates, both calls stop before
#' there are coordinates to inspect.
#'
#' A small residual measures the accuracy of a selected eigenpair. An
#' iterative solve can still miss a lower mode. When the projected span
#' retains its full rank or contains a near-zero mode, `ltsa()` can check
#' up to `eig_k` input columns for a lower-energy direction outside the
#' fitted span. Finding one invalidates that block. This limited check can
#' miss other directions. Compare a stricter solve on the same graph or
#' use `eig_method = "eig"` on small inputs.
#'
#' `eigen$diagnostics$scaled_boundary_gap` is the difference between the
#' first excluded and last selected Ritz values, divided by the larger of
#' one and the estimated largest eigenvalue. `scaled_spare_residual` measures
#' the residual of that excluded direction on the same scale. Both are
#' `NA` when there is no spare direction. If its residual exceeds
#' `resid_tol`, the gap is `NA` and the diagnostics warn about that boundary.
#' A small gap can make individual coordinates unstable even when the
#' embedding is useful. Inspect additional modes with `spectral_dim`.
#'
#' @section Normalized LTSA:
#' Let `D = diag(B)`. With `normalize = TRUE`, the eigensolve is performed on
#' `D^(-1/2) B D^(-1/2)` and the selected vectors are mapped back with
#' `D^(-1/2)`. This solves the generalized eigenproblem `B v = lambda D v`.
#' With `output = "B"`, this normalized operator is returned directly and
#' eigenanalysis is skipped. The optional `B` in a detailed result remains the
#' raw, unnormalized alignment matrix. Normalization requires a positive
#' diagonal weight for each observation. An observation can have zero
#' weight if it is absent from all local fits or if every fit containing
#' it reproduces its unit vector exactly.
#'
#' Normalized LTSA is a distinct estimator with `D`-weighted orthogonality and
#' centering constraints. It is not a graph-cut estimator or merely a
#' conditioning route to ordinary LTSA.
#'
#' @section Precomputed neighbor input:
#' `nn_method` may be a precomputed 1-based neighbor index matrix or an object
#' with an `idx` matrix. With `include_self = TRUE`, each row must include its
#' own row index and have `n_neighbors` columns. With `include_self = FALSE`,
#' the first column must contain the row index and is dropped before LTSA
#' assembly, so the matrix must have `n_neighbors + 1` columns.
#'
#' Alternatively, supply a square sparse adjacency matrix from the Matrix
#' package. This still needs to represent a k-nearest neighbor graph, so the
#' matrix must have one row and column per observation in `X`. Each nonzero
#' off-diagonal entry in row `i`, column `j` makes observation `j` a neighbor
#' of observation `i`. Edge weights are otherwise ignored. Every row must have
#' the same number of nonzero off-diagonal entries.
#'
#' `include_self` determines whether each observation belongs to its own
#' neighborhood. Diagonal entries in the matrix won't affect this. If you supply
#' `n_neighbors`, the number of entries must match this, taking into account
#' the effect of `include_self`.
#'
#' @section Assembly resources:
#' Serial assembly generally uses less temporary storage. Parallel assembly
#' trades additional storage for speed and may compound threaded-BLAS
#' oversubscription.
#'
#' @param X The input data matrix or data frame with one observation per row. If
#'   a data frame is supplied, non-numeric columns are ignored. At least one
#'   numeric column is required.
#' @param n_neighbors The size of local neighborhood (in terms of number of
#'   neighboring sample points) used for manifold approximation. If `NULL`, the
#'   computed-neighbor default is the smaller of `15` and the maximum permitted
#'   by the number of observations and `include_self`; for a precomputed graph
#'   supplied as `nn_method`, it is inferred from the graph. It must be at least
#'   `ndim + 2` so each local projector has a residual direction beyond the
#'   constant and tangent subspaces. Data too small to meet that minimum produce
#'   an error.
#' @param ndim The dimension of the space to embed into.
#' @param spectral_dim Number of nonconstant modes to retain from the fixed LTSA
#'   operator. It defaults to `ndim`. A value greater than `ndim` requires
#'   `output = "result"`; the displayed `embedding` remains `ndim`-dimensional
#'   and the larger block is returned as `spectral_embedding`. An expanded
#'   block can contain at most `n - 3` modes so the candidate span can include
#'   the known null direction and a retained-boundary mode.
#' @param nn_method Method for finding nearest neighbors, or a precomputed
#'   nearest-neighbor graph. Can be one of:
#'   * `"nnd"` Approximate nearest neighbors by Nearest Neighbor Descent.
#'   * `"exact"` Exact nearest neighbors by exhaustively comparing all items.
#'   Slow for large datasets.
#'   * A precomputed nearest-neighbor index matrix.
#'   * A nearest-neighbor result object with an `idx` matrix.
#'   * A square sparse adjacency matrix from the Matrix package, with the same
#'     number of neighbors in every row. See "Precomputed neighbor input" for
#'     the format.
#'
#'   Both searches center the columns in double precision and apply a
#'   common scale for extreme ranges before single-precision distance
#'   calculations. Even exhaustive search can round nearly tied distances
#'   together. Assembly uses the original data.
#' @param eig_method How to carry out the final eigendecomposition. Possible
#'   values are:
#'    * `"auto"` Use dense [base::eigen()] when `n <= dense_n` or
#'      `eig_k >= dense_fraction * n`, and otherwise use
#'      [RSpectra::eigs_sym()]. This is the default.
#'    * `"rspectra"` Use [RSpectra::eigs_sym()] on a shifted matrix, as
#'      when `"auto"` selects RSpectra.
#'    * `"shift_invert"` Use RSpectra in shift-invert mode to target
#'      eigenvalues near zero. This can be faster and recover directions
#'      that ordinary iteration misses. The sparse factorization can also
#'      take much longer or exhaust available memory, depending on how the
#'      neighborhoods connect. Only an explicit request uses this method.
#'    * `"irlba"` Use [irlba::irlba()] as an alternative iterative solver.
#'    * `"svdr"` Use the experimental randomized [irlba::svdr()] route.
#'      Check residuals carefully, as it can miss the requested accuracy.
#'    * `"eig"` or `"eigen"` Use the [base::eigen()] function. This is only
#'      feasible for small datasets and should be used for diagnostic purposes
#'      only. Dense `"eig"` is the better diagnostic reference when algebraic
#'      eigenvalue ordering matters.
#' @param eig_k Number of candidate vectors requested from the final
#'   eigensolver. If `NULL`, the default is
#'   `min(n - 1L, max(12L, spectral_dim + 2L))`, where `n` is the number of
#'   observations. With the default `spectral_dim = ndim`, it must satisfy
#'   `ndim + 1 <= eig_k < n`; the minimum can report that no spare boundary
#'   direction is available. When `spectral_dim > ndim`, it must instead
#'   satisfy `spectral_dim + 2 <= eig_k < n`, leaving room for both the known
#'   null direction and a boundary mode after the retained block. Larger values
#'   give the Rayleigh-Ritz postprocessing a wider candidate span. Dense
#'   eigenanalysis computes the full eigensystem, then retains the lowest
#'   `eig_k` candidate vectors for that postprocessing. After an iterative
#'   convergence failure, try a bounded larger value explicitly; `ltsa()` does
#'   not retry automatically, and a wider request can cost substantially more
#'   without succeeding.
#' @param output What to return:
#'   * `"embedding"` Return the embedding matrix. This is the default.
#'   * `"result"` Return a list containing the embedding, compact eigenanalysis
#'     diagnostics, assembly diagnostics, and optionally `B` and `nn_idx`. When
#'     `spectral_dim > ndim`, it also contains `spectral_embedding` and retained
#'     block diagnostics in `eigen$spectral`.
#'   * `"B"` Skip final eigenanalysis and return the raw alignment matrix when
#'     `normalize = FALSE`, or the normalized operator described above when
#'     `normalize = TRUE`.
#' @param include_B If `TRUE` and `output = "result"`, include the assembled
#'   unnormalized LTSA matrix `B` in the result object. Ignored for other output
#'   modes.
#' @param include_nn If `TRUE` and `output = "result"`, return the neighbor
#'   index matrix as `nn_idx`. Pass it back as `nn_method` with the same row
#'   order and `include_self` setting. Computed graphs have self first.
#'   Supplied index matrices retain their order. With `include_self = FALSE`,
#'   the returned matrix includes the extra self column. Ignored for other
#'   output modes.
#' @param include_self Should an item be part of its own neighborhood? This has
#'   a minor effect on most results, but work by Zhang and co-workers (2017)
#'   suggests that this is in effect the main difference between LTSA and the
#'   Hessian Locally Linear Embedding (HLLE) method, so setting this to `FALSE`
#'   may allow emulating the HLLE method.
#' @param normalize If `TRUE`, rescale LTSA according to how often and how
#'   strongly each observation enters the local alignment calculations. This
#'   can produce an embedding that is less concentrated on a few observations.
#'   The default is `FALSE`. See the "Normalized LTSA" section for details,
#'   including the behavior of `output = "B"`.
#' @param n_threads Nonnegative number of threads for nearest-neighbor
#'   calculation. For reproducibility, use `set.seed()` and `n_threads = 1`
#'   (the default). An iterative solver can use randomness even with exact
#'   neighbors. This setting does not control LTSA matrix assembly.
#' @param n_assembly_threads Number of threads to use when constructing the LTSA
#'   alignment matrix `B` after nearest neighbors are computed. The default
#'   `1` requests serial assembly. Values greater than `1` request parallel
#'   assembly. Peak memory use depends on neighborhood size and overlap. See the
#'   [threading note](https://jlmelville.github.io/flotsam/articles/numerical-diagnostics.html#threading-and-cross-implementation-checks)
#'   about avoiding oversubscription when BLAS is also multithreaded.
#' @param verbose If `TRUE` log information about progress to the console.
#' @param ... Optional eigensolver and diagnostic controls. See the
#'   `Eigensolver controls` section.
#'
#' @section Eigensolver controls:
#' Automatic-selection controls:
#'
#' * `"auto"`: `dense_n` and `dense_fraction`. Dense eigenanalysis is selected
#'   when `n <= dense_n` or `eig_k >= dense_fraction * n`; their defaults are
#'   `100` and `0.5`.
#'
#' Backend controls for explicit iterative methods:
#'
#' * `"rspectra"` and `"shift_invert"` accept `tol`, `maxitr`, and `ncv`. See
#'   \link[RSpectra:eigs_sym]{RSpectra::eigs_sym()} for their meanings. The
#'   default `tol` is `1e-8` both here and when `"auto"` selects RSpectra.
#'   To try a tighter tolerance, use `eig_method = "rspectra", tol = 1e-10`.
#' * `"irlba"`: `tol`, `maxit`, and `reorth`.
#'   See \link[irlba:irlba]{irlba::irlba()} for their meanings.
#' * `"svdr"`: `tol`, `it`, and `extra`. See
#'   \link[irlba:svdr]{irlba::svdr()} for their meanings.
#'
#' These are the backend controls exposed by `ltsa()`; other arguments accepted
#' by the underlying packages are not automatically available. Values for the
#' listed controls are passed to the selected backend unchanged.
#'
#' `resid_tol` and `gap_tol` set diagnostic thresholds for scaled Ritz residuals
#' and the Ritz boundary gap. They default to `1e-5` and `1e-4`, respectively.
#' They are accepted for every eigensolver mode and do not affect backend
#' selection.
#' Dense `"eig"`/`"eigen"` accepts only these diagnostic controls.
#'
#' `shift_eps` controls the positive shift margin for `"rspectra"`,
#' `"irlba"`, and `"svdr"` and defaults to `1e-6`. The `"shift_invert"`
#' method sets its own small negative shift. If factorization fails or
#' too few vectors converge, the call stops without trying another method.
#'
#' The requested policy or canonical method is stored in `eigen$method`
#' (`"eigen"` becomes `"eig"`), while `eigen$backend$name` identifies the
#' backend actually used (`"dense_eigen"`, `"rspectra"`, `"irlba"`, or
#' `"svdr"`). For `"shift_invert"` the backend is `"rspectra"`.
#' `output = "B"` does not accept eigenanalysis controls in `...`.
#'
#' @return With `output = "embedding"`, an `n` by `ndim` embedding matrix. With
#'   `output = "B"`, the raw LTSA alignment matrix when `normalize = FALSE`, or
#'   the normalized operator supplied to eigenanalysis when `normalize = TRUE`.
#'   With `output = "result"`, a list of class `ltsa_result` containing
#'   `embedding`, compact `eigen` solve information, and `assembly` details
#'   about neighbors, local rank, components, assembly route and threads.
#'   When `spectral_dim > ndim`,
#'   `spectral_embedding` contains the retained `n` by `spectral_dim` block,
#'   `eigen` continues to describe the displayed prefix, and `eigen$spectral`
#'   describes the retained block. Each has its own boundary diagnostics.
#'   Printing the result shows the fit dimensions, assembly counts, solver,
#'   and the status and messages for each block. Use `result$embedding` to
#'   inspect the coordinates.
#'   `assembly$neighbor_elapsed` times the search backend in seconds, excluding
#'   input preparation and row processing. It is `NA` for supplied graphs.
#'   `nn_idx` is a 1-based integer matrix when `include_nn = TRUE`.
#'   The raw, unnormalized `B` is also included when `include_B = TRUE`.
#'
#' @references
#' Zhang, Z., & Zha, H. (2004).
#' Principal manifolds and nonlinear dimensionality reduction via tangent space alignment.
#' *SIAM journal on scientific computing*, *26*(1), 313-338.
#' <https://doi.org/10.1137/S1064827502419154>
#'
#' Zhang, S., Ma, Z., & Tan, H. (2017).
#' On the Equivalence of HLLE and LTSA.
#' *IEEE transactions on cybernetics*, *48*(2), 742-753.
#' <https://doi.org/10.1109/TCYB.2017.2655338>
#'
#' @examples
#' # The default return is the embedding matrix.
#' small_iris <- iris[51:150, 1:4]
#' iris_embedding <- ltsa(
#'   small_iris,
#'   n_neighbors = 12,
#'   nn_method = "exact"
#' )
#'
#' # Request compact eigenanalysis and assembly diagnostics.
#' iris_result <- ltsa(
#'   small_iris,
#'   n_neighbors = 12,
#'   nn_method = "exact",
#'   eig_k = 8,
#'   include_nn = TRUE,
#'   output = "result"
#' )
#' iris_result
#' iris_result$eigen$diagnostics
#'
#' # Compare shift-invert on the same neighborhoods.
#' inverse_fit <- ltsa(
#'   small_iris,
#'   nn_method = iris_result$nn_idx,
#'   eig_method = "shift_invert",
#'   eig_k = 8,
#'   output = "result"
#' )
#' inverse_fit$eigen$status
#'
#' normalized <- ltsa(
#'   small_iris,
#'   nn_method = iris_result$nn_idx,
#'   normalize = TRUE
#' )
#'
#' # Retain extra modes without changing the local tangent dimension.
#' iris_block <- ltsa(
#'   small_iris,
#'   n_neighbors = 12,
#'   nn_method = "exact",
#'   eig_method = "eig",
#'   eig_k = 6,
#'   output = "result",
#'   spectral_dim = 4
#' )
#' dim(iris_block$spectral_embedding)
#' iris_block$eigen$diagnostics$scaled_boundary_gap
#' iris_block$eigen$spectral$diagnostics$scaled_boundary_gap
#'
#' # Return the raw LTSA alignment matrix.
#' iris_B <- ltsa(
#'   small_iris,
#'   n_neighbors = 12,
#'   nn_method = "exact",
#'   output = "B"
#' )
#' dim(iris_B)
#' @export
ltsa <-
  function(
    X,
    n_neighbors = NULL,
    ndim = 2,
    nn_method = "nnd",
    eig_method = "auto",
    eig_k = NULL,
    output = c("embedding", "result", "B"),
    include_B = FALSE,
    include_self = TRUE,
    normalize = FALSE,
    n_threads = 1,
    n_assembly_threads = 1,
    verbose = FALSE,
    ...,
    spectral_dim = ndim,
    include_nn = FALSE
  ) {
    output <- match.arg(output)
    X <- prepare_input_matrix(X)
    validated <- validate_arguments(
      X = X,
      n_neighbors = n_neighbors,
      ndim = ndim,
      spectral_dim = spectral_dim,
      nn_method = nn_method,
      eig_method = eig_method,
      eig_k = eig_k,
      output = output,
      include_B = include_B,
      include_nn = include_nn,
      include_self = include_self,
      normalize = normalize,
      n_threads = n_threads,
      n_assembly_threads = n_assembly_threads,
      verbose = verbose
    )

    eigen_args <- validate_eigen_controls(
      args = list(...),
      eig_method = validated$eig_method,
      output = validated$output
    )

    neighbors <- prepare_neighbors(
      X = X,
      n_neighbors = validated$n_neighbors,
      nn_method = validated$nn_method,
      nn_idx = validated$nn_idx,
      include_self = validated$include_self,
      n_threads = validated$n_threads,
      verbose = validated$verbose
    )

    report_progress("Assembling LTSA matrix", verbose = validated$verbose)
    assembly <- assemble_alignment_matrix(
      X = X,
      nn_idx = neighbors$nn_idx,
      ndim = validated$ndim,
      include_self = validated$include_self,
      n_assembly_threads = validated$n_assembly_threads,
      verbose = validated$verbose
    )
    B <- assembly$B

    if (assembly$rank_deficient_count > 0) {
      warning(
        assembly$rank_deficient_count,
        " local neighborhoods had numerical rank below ndim = ",
        validated$ndim,
        "; lower-dimensional local bases were used. Minimum local rank was ",
        assembly$min_local_rank,
        ".",
        call. = FALSE
      )
    }

    operator <- B
    if (validated$normalize) {
      report_progress("Forming normalized Bsym", verbose = validated$verbose)
      normalization <- normalize_sparse_operator(operator)
      operator <- normalization$normalized_operator
    }

    if (identical(validated$output, "B")) {
      return(operator)
    }

    report_progress("Performing eigenanalysis", verbose = validated$verbose)

    # Projection and the lower-energy check share the same unit vector.
    null_vector <- if (validated$normalize) {
      q <- normalization$null_vector
      q / sqrt(sum(q * q))
    } else {
      default_null_vector(nrow(operator))
    }
    eigenanalysis <- tryCatch(
      {
        run_eigenanalysis(
          B = operator,
          X = X,
          symmetrize = validated$normalize,
          ndim = validated$ndim,
          spectral_dim = validated$spectral_dim,
          eig_method = validated$eig_method,
          eig_k = validated$eig_k,
          eigen_args = eigen_args,
          null_vector = null_vector,
          verbose = validated$verbose
        )
      },
      error = function(e) {
        stop("Eigenanalysis failed: ", conditionMessage(e), call. = FALSE)
      }
    )
    spectral_dimnames <- list(
      rownames(X),
      paste0("LTSA", seq_len(validated$spectral_dim))
    )
    spectral_embedding <- eigenanalysis$vectors
    if (validated$normalize) {
      spectral_embedding <- normalization$inv_sqrt_diagonal * spectral_embedding
    }
    dimnames(spectral_embedding) <- spectral_dimnames
    embedding <- spectral_embedding[,
      seq_len(validated$ndim),
      drop = FALSE
    ]

    if (identical(validated$output, "embedding")) {
      signal_eigen_status(eigenanalysis$eigen)
      signal_effective_component_status(assembly$diagnostics)
    }

    report_progress("Finished", verbose = validated$verbose)
    if (identical(validated$output, "embedding")) {
      return(embedding)
    }

    eigen_summary <- list(
      method = validated$eig_method,
      normalized = isTRUE(validated$normalize),
      eig_k = eigenanalysis$eigen$eig_k,
      values = eigenanalysis$eigen$values,
      ritz_values = eigenanalysis$eigen$ritz_values,
      residuals = eigenanalysis$eigen$residuals,
      rank = eigenanalysis$eigen$rank,
      lambda_max = eigenanalysis$eigen$lambda_max,
      status = eigenanalysis$eigen$status,
      messages = eigenanalysis$eigen$messages,
      backend = eigenanalysis$eigen$backend,
      diagnostics = eigenanalysis$eigen$diagnostics
    )
    result <- list(embedding = embedding)
    if (validated$spectral_dim > validated$ndim) {
      spectral_eigen <- eigenanalysis$spectral_eigen
      eigen_summary$spectral <- list(
        dimension = validated$spectral_dim,
        values = spectral_eigen$values,
        residuals = spectral_eigen$residuals,
        rank = spectral_eigen$rank,
        status = spectral_eigen$status,
        messages = spectral_eigen$messages,
        diagnostics = spectral_eigen$diagnostics
      )
      result$spectral_embedding <- spectral_embedding
    }
    result$eigen <- eigen_summary
    result$assembly <- merge_named_lists(
      list(
        n_neighbors = as.integer(validated$n_neighbors),
        include_self = isTRUE(validated$include_self),
        neighbor_source = neighbors$source,
        neighbor_elapsed = as.numeric(neighbors$elapsed),
        rank_deficient_count = assembly$rank_deficient_count,
        min_local_rank = assembly$min_local_rank
      ),
      assembly$diagnostics
    )
    if (validated$include_B) {
      result$B <- B
    }
    if (validated$include_nn) {
      result$nn_idx <- neighbors$nn_idx
    }
    structure(result, class = "ltsa_result")
  }

signal_eigen_status <- function(eigen) {
  if (identical(eigen$status, "ok")) {
    return(invisible(NULL))
  }

  message <- paste(eigen$messages, collapse = " ")
  if (identical(eigen$status, "invalid")) {
    stop(
      "LTSA eigenanalysis status is invalid: ",
      message,
      call. = FALSE
    )
  }

  if (identical(eigen$status, "warning")) {
    warning(
      "LTSA eigenanalysis status is warning: ",
      message,
      call. = FALSE
    )
  }

  invisible(NULL)
}

signal_effective_component_status <- function(assembly) {
  if (assembly$component_count <= 1L) {
    return(invisible(NULL))
  }

  displayed_sizes <- utils::head(assembly$component_sizes, 8L)
  size_summary <- paste(displayed_sizes, collapse = ", ")
  if (length(assembly$component_sizes) > length(displayed_sizes)) {
    size_summary <- paste0(size_summary, ", ...")
  }
  warning(
    "The effective-neighborhood co-membership graph has ",
    assembly$component_count,
    " disconnected components (sizes: ",
    size_summary,
    "). Inspect output = \"result\" component diagnostics and increase ",
    "n_neighbors or revise neighbor construction so effective neighborhoods ",
    "overlap.",
    call. = FALSE
  )
  invisible(NULL)
}
