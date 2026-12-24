#' Fit a two-dimensional map by orthogonal LTSA
#'
#' [ltsa()] allows each neighborhood to stretch and shear. Orthogonal LTSA
#' keeps the distances in each local PCA projection fixed and fits the map
#' to these overlapping projections by least squares.
#'
#' @inheritParams ltsa
#' @param n_neighbors Number of points used for both PCA and alignment in
#'   each neighborhood, at least four. Defaults to the neighborhood size
#'   in a supplied graph or up to 15 points when computing neighbors.
#' @param nn_method Use `"nnd"` or `"exact"` to find neighbors, or supply an
#'   index matrix, a list with an `idx` matrix or a sparse adjacency matrix
#'   as in [ltsa()].
#' @param include_self Include each observation in its own neighborhood?
#'   If `FALSE`, put the observation's own index in the first column of a
#'   supplied index matrix. This extra column is removed before fitting.
#' @param init Starting coordinates. By default (`NULL`), use ordinary
#'   [ltsa()] on the same neighborhoods and report its eigenanalysis
#'   warnings and errors. To skip the initial fit, supply a finite numeric
#'   matrix with two columns and one row per observation in the order of `X`.
#' @param tol Nonnegative stopping tolerance. Stop when the absolute change
#'   in loss between consecutive placements is at most `tol` times the sum
#'   of squares of the centered local PCA scores across all neighborhoods.
#' @param max_iter Maximum number of updates after initialization. Set
#'   `max_iter = 1` to align the local scores and place the points once.
#' @return A list with the following components.
#' * `embedding` is the last centered two-column map in the units of `X`,
#'   with rows in input order. A common rotation or reflection is arbitrary.
#' * `loss` gives the sum of squared alignment errors after each placement
#'   in the refinement.
#' * `converged` indicates whether the stopping tolerance was met. This
#'   is always `FALSE` with `max_iter = 1` because the test needs two losses.
#' * `nn_idx` contains the neighbor indices and `n_neighbors` gives the
#'   number of points used in each neighborhood. To continue, pass `nn_idx`
#'   as `nn_method` with the same `include_self` and use `embedding` as `init`.
#'
#' @details
#' Each update follows Zhang and Zha, Appendix A. In each neighborhood,
#' rotate or reflect the centered, unwhitened PCA scores to best match
#' the current map. With these transformations fixed, solve jointly for
#' all point positions and neighborhood translations. Each occurrence of
#' a point has equal weight. The starting map and stopping rule are choices
#' made here.
#'
#' The neighborhoods must connect all observations. The fit stops if a
#' neighborhood has fewer than two independent directions, the second and
#' third principal components are tied, or a local alignment is singular.
#'
#' Connectivity alone cannot establish the shape. Two regions joined at
#' one point can pivot around it. With two shared points a region can
#' stay flipped across their line even at zero loss. The fit can converge
#' in either case. Check distances across regions against independent
#' information when available.
#'
#' @references
#' Zhang and Zha (2004). Principal Manifolds and Nonlinear Dimensionality
#' Reduction via Tangent Space Alignment. Appendix A, equation (1.21).
#' <https://www.math.ucdavis.edu/~saito/data/high-dimensions/LTSA_SISC7.pdf#page=25>
#' @examples
#' # A half-cylinder of radius 1 and height 1 unrolls to a rectangle
#' # that is pi times as wide as it is tall.
#' set.seed(42)
#' theta <- runif(200, 0, pi)
#' height <- runif(200)
#' x <- cbind(cos(theta), sin(theta), height)
#'
#' # Take one update from ordinary LTSA, then continue on the same patches.
#' ordinary <- ltsa(
#'   x, n_neighbors = 15, nn_method = "exact",
#'   output = "result", include_nn = TRUE
#' )
#' one <- orthogonal_ltsa(
#'   x, nn_method = ordinary$nn_idx, init = ordinary$embedding, max_iter = 1
#' )
#' fit <- orthogonal_ltsa(x, nn_method = one$nn_idx, init = one$embedding)
#' fit$converged
#'
#' # Use the known flat coordinates only to compare the shapes. Allow
#' # translation, rotation or reflection, and one overall change of scale.
#' truth <- scale(cbind(theta, height), scale = FALSE)
#' align <- function(z) {
#'   z <- scale(z, scale = FALSE)
#'   s <- svd(crossprod(z, truth))
#'   z %*% tcrossprod(s$u, s$v) * (sum(s$d) / sum(z^2))
#' }
#' maps <- list(
#'   "Ordinary LTSA" = ordinary$embedding,
#'   "One update" = one$embedding,
#'   "Converged" = fit$embedding
#' )
#' maps <- lapply(maps, align)
#'
#' # RMS error relative to the spread of the flat coordinates, in percent.
#' shape_error <- function(z) sqrt(sum((z - truth)^2) / sum(truth^2))
#' round(100 * vapply(maps, shape_error, numeric(1)), 2)
#'
#' # Color by angle and draw the true rectangle with dashed lines.
#' # Equal axis units make the change in aspect ratio visible.
#' panels <- c(list("Flat coordinates" = truth), maps)
#' cols <- hcl.colors(length(theta), "viridis")[rank(theta)]
#' old <- par(mfrow = c(2, 2), mar = c(1, 1, 3, 1))
#' for (label in names(panels)) {
#'   plot(
#'     panels[[label]], main = label, asp = 1, axes = FALSE,
#'     xlab = "", ylab = "", xlim = c(-1.8, 1.8), ylim = c(-1.2, 1.2),
#'     col = cols, pch = 16
#'   )
#'   rect(
#'     -mean(theta), -mean(height), pi - mean(theta), 1 - mean(height), lty = 2
#'   )
#' }
#' par(old)
#' @export
orthogonal_ltsa <- function(
  X,
  n_neighbors = NULL,
  nn_method = "nnd",
  include_self = TRUE,
  init = NULL,
  tol = 1e-8,
  max_iter = 2048L,
  n_threads = 1
) {
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    stop("tol must be a finite nonnegative number", call. = FALSE)
  }
  max_iter <- check_whole_number(max_iter, "max_iter", min = 1)
  X <- prepare_input_matrix(X)
  if (is.null(init)) {
    start <- ltsa(
      X,
      n_neighbors = n_neighbors,
      nn_method = nn_method,
      include_self = include_self,
      n_threads = n_threads,
      output = "result",
      include_nn = TRUE
    )
    signal_eigen_status(start$eigen)
    init <- start$embedding
    nn_idx <- start$nn_idx
  } else {
    check_input_matrix(X)
    if (
      !is.matrix(init) ||
        !is.numeric(init) ||
        nrow(init) != nrow(X) ||
        ncol(init) != 2L ||
        !all(is.finite(init))
    ) {
      stop(
        "init must be NULL or a finite numeric matrix with two columns ",
        "and one row per observation",
        call. = FALSE
      )
    }
    init <- prepare_input_matrix(init)
    settings <- validate_neighborhood(
      nrow(X),
      n_neighbors,
      2L,
      nn_method,
      include_self,
      n_threads
    )
    nn_idx <- prepare_neighbors(
      X,
      settings$n_neighbors,
      settings$nn_method,
      settings$nn_idx,
      settings$include_self,
      settings$n_threads
    )$nn_idx
  }

  members <- effective_weight_indices(nn_idx, include_self)
  fit <- fit_orthogonal_map(X, members, init, tol, max_iter)
  dimnames(fit$embedding) <- list(rownames(X), c("OLTSA1", "OLTSA2"))
  fit$nn_idx <- nn_idx
  fit$n_neighbors <- ncol(members)
  fit
}

# Subtract an observed row first, as in ordinary LTSA. A large common
# offset can otherwise round the patch mean away from the local plane.
center_patch <- function(x) {
  delta <- sweep(x, 2L, x[1L, ])
  sweep(delta, 2L, colMeans(delta))
}

# With observations in rows, equation (4.6) gives U[, 1:2] D[1:2, 1:2].
orthogonal_scores <- function(X, members) {
  n <- nrow(members)
  u <- v <- matrix(0, n, ncol(members))
  for (i in seq_len(n)) {
    patch <- X[members[i, ], , drop = FALSE]
    pca <- svd(center_patch(patch), nu = 2L, nv = 0L)
    d <- pca$d
    third <- if (length(d) > 2L) d[3L] else 0
    if (length(d) < 2L || d[2L] - third <= 100 * .Machine$double.eps * d[1L]) {
      stop(
        "Cannot determine the local PCA plane in neighborhood ",
        i,
        call. = FALSE
      )
    }
    u[i, ] <- pca$u[, 1L] * d[1L]
    v[i, ] <- pca$u[, 2L] * d[2L]
  }
  list(u = u - rowMeans(u), v = v - rowMeans(v))
}

# Each row models point - translation = transformed local score. Fix the
# last translation at zero. Only the right hand side changes between steps.
orthogonal_placement <- function(members) {
  n <- nrow(members)
  k <- ncol(members)
  transposed <- t(members)
  components <- compute_effective_components_cpp(transposed, n, k)
  if (components$component_count > 1L) {
    stop(
      "Neighborhoods must connect all observations. n_neighbors = ",
      k,
      " gives ",
      components$component_count,
      " components.",
      call. = FALSE
    )
  }
  point <- as.vector(transposed)
  view <- rep(seq_len(n), each = k)
  rows <- seq_along(point)
  design <- Matrix::sparseMatrix(
    i = c(rows, rows),
    j = c(point, n + view),
    x = rep(c(1, -1), each = length(rows))
  )
  design <- design[, -ncol(design), drop = FALSE]
  list(
    design = design,
    factor = Matrix::Cholesky(Matrix::crossprod(design), LDL = FALSE)
  )
}

# Nearest orthogonal matrices for a batch of 2 x 2 blocks, in row order.
# The determinant selects the rotation or reflection in Lemma A.1.
orthogonal_blocks <- function(a, b, c, d) {
  size <- pmax(abs(a), abs(b), abs(c), abs(d))
  a <- a / size
  b <- b / size
  c <- c / size
  d <- d / size
  det <- a * d - b * c
  bad <- !is.finite(det) |
    abs(det) <= 100 * .Machine$double.eps * (a * a + b * b + c * c + d * d)
  if (any(bad)) {
    stop(
      "Cannot determine the orientation of neighborhood ",
      which(bad)[1L],
      call. = FALSE
    )
  }
  s <- sign(det)
  x <- a + s * d
  y <- c - s * b
  cbind(x, -s * y, y, s * x) / sqrt(x * x + y * y)
}

align_scores <- function(scores, members, xy) {
  n <- nrow(xy)
  centered <- function(z) {
    m <- matrix(z[members], nrow = n)
    m <- m - m[, 1L]
    m - rowMeans(m)
  }
  x <- centered(xy[, 1L])
  y <- centered(xy[, 2L])
  orthogonal_blocks(
    rowSums(scores$u * x),
    rowSums(scores$u * y),
    rowSums(scores$v * x),
    rowSums(scores$v * y)
  )
}

place_scores <- function(scores, q, placement) {
  aligned <- cbind(
    as.vector(t(scores$u * q[, 1] + scores$v * q[, 3])),
    as.vector(t(scores$u * q[, 2] + scores$v * q[, 4]))
  )
  design <- placement$design
  rhs <- Matrix::crossprod(design, aligned)
  solution <- Matrix::solve(placement$factor, rhs)
  xy <- as.matrix(solution[seq_len(nrow(q)), , drop = FALSE])
  loss <- sum((design %*% solution - aligned)^2)
  if (!is.finite(loss)) {
    stop("Non-finite placement loss", call. = FALSE)
  }
  list(embedding = sweep(xy, 2L, colMeans(xy)), loss = loss)
}

fit_orthogonal_map <- function(X, members, init, tol, max_iter) {
  placement <- orthogonal_placement(members)
  scores <- orthogonal_scores(X, members)
  energy <- sum(scores$u^2) + sum(scores$v^2)
  if (!is.finite(energy) || energy == 0) {
    stop("Rescale X to give finite, positive local energy", call. = FALSE)
  }
  xy <- init
  loss <- numeric()
  converged <- FALSE
  for (step in seq_len(max_iter)) {
    q <- align_scores(scores, members, xy)
    fit <- place_scores(scores, q, placement)
    xy <- fit$embedding
    loss[step] <- fit$loss
    if (step > 1L && abs(loss[step - 1L] - loss[step]) <= tol * energy) {
      converged <- TRUE
      break
    }
  }
  list(embedding = xy, loss = loss, converged = converged)
}
