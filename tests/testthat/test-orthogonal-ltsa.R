# Independent planar check. Project onto the feature covariance eigenvectors,
# choose the better complex rotation or reflection, then eliminate translations
# by centering each block of a dense least-squares design.
dense_orthogonal_step <- function(X, idx, init) {
  center <- function(z) sweep(z, 2L, colMeans(z))
  n <- nrow(X)
  design <- diag(n)
  patches <- lapply(seq_len(n), function(i) {
    rows <- idx[i, ]
    x <- center(X[rows, ])
    basis <- eigen(crossprod(x), symmetric = TRUE)$vectors[, 1:2]
    scores <- x %*% basis
    target <- center(init[rows, ])
    z <- complex(real = scores[, 1], imaginary = scores[, 2])
    y <- complex(real = target[, 1], imaginary = target[, 2])
    candidates <- cbind(z, Conj(z))
    correlations <- colSums(Conj(candidates) * y)
    j <- which.max(Mod(correlations))
    aligned <- candidates[, j] * correlations[j] / Mod(correlations[j])
    list(A = center(design[rows, ]), b = cbind(Re(aligned), Im(aligned)))
  })
  A <- do.call(rbind, lapply(patches, "[[", "A"))
  b <- do.call(rbind, lapply(patches, "[[", "b"))
  # Fix the first point at the origin before centering the map.
  xy <- center(rbind(0, qr.solve(A[, -1], b)))
  list(embedding = xy, loss = sum((A %*% xy - b)^2), energy = sum(b^2))
}

test_that("local alignments allow either handedness without changing scale", {
  # Inspect the transformed patch before global placement mixes its rows
  # with observations from other patches.
  scores <- rbind(c(2, 0), c(-2, 0), c(0, 1), c(0, -1))
  for (sign in c(-1, 1)) {
    expected <- cbind(scores[, 2], sign * scores[, 1])
    target <- sweep(expected, 2L, c(2, 3), "*") + 10
    block <- crossprod(scores, target)
    q <- flotsam:::orthogonal_blocks(
      block[1, 1],
      block[1, 2],
      block[2, 1],
      block[2, 2]
    )
    aligned <- scores %*% matrix(q, 2L, byrow = TRUE)
    expect_lt(max(abs(aligned - expected)), 1e-13)
  }
})

test_that("successive placements match planar fits and dense least squares", {
  set.seed(37)
  X <- matrix(rnorm(48), 12, 4)
  init <- X[, 1:2]
  idx <- make_precomputed_neighbor_indices(nrow(X), 7L, TRUE)
  xy <- init
  for (i in 1:4) {
    ref <- dense_orthogonal_step(X, idx, xy)
    fit <- orthogonal_ltsa(X, nn_method = idx, init = init, max_iter = i)
    expect_false(fit$converged)
    expect_length(fit$loss, i)
    expect_lt(max(abs(fit$embedding - ref$embedding)), 1e-11)
    expect_lt(abs(fit$loss[i] - ref$loss), 1e-11)
    xy <- ref$embedding
  }

  tol <- 1e-7
  fit <- orthogonal_ltsa(X, nn_method = idx, init = init, tol = tol)
  decreases <- -diff(fit$loss)
  expect_true(fit$converged)
  expect_true(all(decreases >= -1e-12))
  expect_true(all(head(decreases, -1) > tol * ref$energy))
  expect_lte(abs(tail(decreases, 1)), tol * ref$energy)
})

test_that("a reflected exact plane retains its distances and orientation", {
  x <- cbind(u = 1:9, v = sin(1:9))
  rownames(x) <- letters[1:9]
  idx <- make_precomputed_neighbor_indices(9L, 5L, TRUE)
  init <- cbind(-x[, 1] + 100, x[, 2] - 200)
  fit <- orthogonal_ltsa(x, nn_method = idx, init = init)
  expect_true(fit$converged)
  expect_length(fit$loss, 2)
  expect_lt(max(fit$loss), 1e-22)
  expect_identical(rownames(fit$embedding), rownames(x))
  expect_lt(max(abs(fit$embedding - scale(init, scale = FALSE))), 1e-11)
  expect_lt(max(abs(dist(fit$embedding) - dist(x))), 1e-11)
})

test_that("large translations preserve a tilted plane", {
  # The patch means have fractions below the spacing at the new origin.
  x <- cbind(c(0, 2, 3, 1, 7, 9, 6), c(0, 4, 2, 4, 7, 8, 10))
  X <- cbind(x, rowSums(x))
  idx <- make_precomputed_neighbor_indices(7L, 5L, TRUE)
  fit <- orthogonal_ltsa(X, nn_method = idx, init = x)
  moved <- orthogonal_ltsa(X + 2^51, nn_method = idx, init = x + 2^51)
  expect_equal(moved$embedding, fit$embedding, tolerance = 1e-12)
  expect_equal(moved$loss, fit$loss, tolerance = 1e-12)
})

test_that("ordinary starts, supplied neighborhoods and restarts agree", {
  set.seed(51)
  X <- matrix(rnorm(72), 24, 3)
  df <- data.frame(X, group = letters[1:24])
  start <- ltsa(
    df,
    n_neighbors = 10,
    nn_method = "exact",
    include_self = FALSE,
    output = "result",
    include_nn = TRUE
  )
  fit <- orthogonal_ltsa(df, 10, "exact", include_self = FALSE)
  expect_identical(fit$nn_idx, start$nn_idx)
  expect_identical(fit$n_neighbors, 10L)
  expect_true(fit$converged)
  one <- orthogonal_ltsa(df, 10, "exact", include_self = FALSE, max_iter = 1L)
  expect_length(one$loss, 1L)
  expect_false(one$converged)
  supplied <- orthogonal_ltsa(
    df,
    nn_method = list(idx = start$nn_idx),
    include_self = FALSE,
    init = start$embedding,
    max_iter = 1L
  )
  expect_equal(supplied, one)
  expect_equal(one$loss, fit$loss[1])
  ref <- dense_orthogonal_step(X, start$nn_idx[, -1], start$embedding)
  expect_lt(max(abs(one$embedding - ref$embedding)), 1e-11)
  rest <- orthogonal_ltsa(
    df,
    nn_method = one$nn_idx,
    include_self = FALSE,
    init = one$embedding
  )
  expect_equal(c(one$loss, rest$loss), fit$loss)
  expect_equal(rest$embedding, fit$embedding)
})

test_that("input scale sets distances and squared loss, not stopping steps", {
  set.seed(19)
  X <- matrix(rnorm(36), 12, 3)
  init <- X[, 1:2]
  fit <- orthogonal_ltsa(X, n_neighbors = 7, nn_method = "exact", init = init)
  graph <- Matrix::sparseMatrix(
    i = rep(1:12, ncol(fit$nn_idx)),
    j = as.vector(fit$nn_idx),
    x = 1
  )
  small <- orthogonal_ltsa(X * 1e-8, nn_method = graph, init = init)
  expect_true(small$converged)
  expect_equal(small$loss * 1e16, fit$loss, tolerance = 1e-9)
  expect_equal(small$embedding * 1e8, fit$embedding, tolerance = 1e-9)
})

test_that("weak overlap can preserve a wrong flip even at zero loss", {
  x <- cbind(c(0, 2, 0, 2, 0, 2), c(0, 0, 1, 1, -1, -1))
  idx <- rbind(c(1, 2, 3, 4), c(1, 2, 5, 6))[c(1, 2, 1, 1, 2, 2), ]
  folded <- cbind(x[, 1], abs(x[, 2]))
  fit <- orthogonal_ltsa(x, nn_method = idx, init = folded)
  expect_true(fit$converged)
  expect_lt(max(fit$loss), 1e-24)
  expect_lt(max(abs(fit$embedding[3, ] - fit$embedding[5, ])), 1e-12)
  expect_equal(x[3, 2] - x[5, 2], 2)
})

test_that("ambiguous directions and disconnected observations fail explicitly", {
  x <- cbind(1:8, sin(1:8))
  idx <- make_precomputed_neighbor_indices(8L, 4L, TRUE)
  line <- cbind(1:8, 1:8)
  expect_error(orthogonal_ltsa(line, nn_method = idx, init = x), "PCA plane")
  expect_error(orthogonal_ltsa(x, nn_method = idx, init = line), "orientation")
  tied <- rbind(diag(3), -diag(3))
  expect_error(
    orthogonal_ltsa(tied, nn_method = "exact", init = x[1:6, ]),
    "PCA plane"
  )
  disjoint <- rbind(1:4, 5:8)[rep(1:2, each = 4), ]
  expect_error(orthogonal_ltsa(x, nn_method = disjoint, init = x), "connect")
})

test_that("orthogonal LTSA validates controls and supplied data before fitting", {
  x <- cbind(1:6, sin(1:6))
  expect_error(orthogonal_ltsa(x, init = x[-1, ]), "init")
  expect_error(orthogonal_ltsa(x, init = x * Inf), "init")
  expect_error(orthogonal_ltsa(x, init = cbind(x, 0)), "init")
  expect_error(orthogonal_ltsa(x * Inf, init = x), "finite")
  expect_error(orthogonal_ltsa(x, init = x, n_neighbors = 3), "n_neighbors")
  expect_error(
    orthogonal_ltsa(x, init = x, nn_method = matrix(1, 6, 4)),
    "duplicate"
  )
  for (bad in list(-1, Inf, NA, "small", c(1, 2))) {
    expect_error(orthogonal_ltsa(x, tol = bad), "tol")
    expect_error(orthogonal_ltsa(x, max_iter = bad), "max_iter")
  }
  expect_error(orthogonal_ltsa(x, max_iter = 0), "max_iter")
  expect_error(orthogonal_ltsa(x, max_iter = 1.5), "max_iter")
  expect_error(orthogonal_ltsa(x, max_iter = 2^31), "max_iter")
})
