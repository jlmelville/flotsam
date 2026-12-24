# Fit a two-dimensional map by orthogonal LTSA

[`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md)
allows each neighborhood to stretch and shear. Orthogonal LTSA keeps the
distances in each local PCA projection fixed and fits the map to these
overlapping projections by least squares.

## Usage

``` r
orthogonal_ltsa(
  X,
  n_neighbors = NULL,
  nn_method = "nnd",
  include_self = TRUE,
  init = NULL,
  tol = 1e-08,
  max_iter = 2048L,
  n_threads = 1
)
```

## Arguments

- X:

  The input data matrix or data frame with one observation per row. If a
  data frame is supplied, non-numeric columns are ignored. At least one
  numeric column is required.

- n_neighbors:

  Number of points used for both PCA and alignment in each neighborhood,
  at least four. Defaults to the neighborhood size in a supplied graph
  or up to 15 points when computing neighbors.

- nn_method:

  Use `"nnd"` or `"exact"` to find neighbors, or supply an index matrix,
  a list with an `idx` matrix or a sparse adjacency matrix as in
  [`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md).

- include_self:

  Include each observation in its own neighborhood? If `FALSE`, put the
  observation's own index in the first column of a supplied index
  matrix. This extra column is removed before fitting.

- init:

  Starting coordinates. By default (`NULL`), use ordinary
  [`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md) on
  the same neighborhoods and report its eigenanalysis warnings and
  errors. To skip the initial fit, supply a finite numeric matrix with
  two columns and one row per observation in the order of `X`.

- tol:

  Nonnegative stopping tolerance. Stop when the absolute change in loss
  between consecutive placements is at most `tol` times the sum of
  squares of the centered local PCA scores across all neighborhoods.

- max_iter:

  Maximum number of updates after initialization. Set `max_iter = 1` to
  align the local scores and place the points once.

- n_threads:

  Nonnegative number of threads for nearest-neighbor calculation. For
  reproducibility, use
  [`set.seed()`](https://rdrr.io/r/base/Random.html) and `n_threads = 1`
  (the default). An iterative solver can use randomness even with exact
  neighbors. This setting does not control LTSA matrix assembly.

## Value

A list with the following components.

- `embedding` is the last centered two-column map in the units of `X`,
  with rows in input order. A common rotation or reflection is
  arbitrary.

- `loss` gives the sum of squared alignment errors after each placement
  in the refinement.

- `converged` indicates whether the stopping tolerance was met. This is
  always `FALSE` with `max_iter = 1` because the test needs two losses.

- `nn_idx` contains the neighbor indices and `n_neighbors` gives the
  number of points used in each neighborhood. To continue, pass `nn_idx`
  as `nn_method` with the same `include_self` and use `embedding` as
  `init`.

## Details

Each update follows Zhang and Zha, Appendix A. In each neighborhood,
rotate or reflect the centered, unwhitened PCA scores to best match the
current map. With these transformations fixed, solve jointly for all
point positions and neighborhood translations. Each occurrence of a
point has equal weight. The starting map and stopping rule are choices
made here.

The neighborhoods must connect all observations. The fit stops if a
neighborhood has fewer than two independent directions, the second and
third principal components are tied, or a local alignment is singular.

Connectivity alone cannot establish the shape. Two regions joined at one
point can pivot around it. With two shared points a region can stay
flipped across their line even at zero loss. The fit can converge in
either case. Check distances across regions against independent
information when available.

## References

Zhang and Zha (2004). Principal Manifolds and Nonlinear Dimensionality
Reduction via Tangent Space Alignment. Appendix A, equation (1.21).
<https://www.math.ucdavis.edu/~saito/data/high-dimensions/LTSA_SISC7.pdf#page=25>

## Examples

``` r
# A half-cylinder of radius 1 and height 1 unrolls to a rectangle
# that is pi times as wide as it is tall.
set.seed(42)
theta <- runif(200, 0, pi)
height <- runif(200)
x <- cbind(cos(theta), sin(theta), height)

# Take one update from ordinary LTSA, then continue on the same patches.
ordinary <- ltsa(
  x, n_neighbors = 15, nn_method = "exact",
  output = "result", include_nn = TRUE
)
one <- orthogonal_ltsa(
  x, nn_method = ordinary$nn_idx, init = ordinary$embedding, max_iter = 1
)
fit <- orthogonal_ltsa(x, nn_method = one$nn_idx, init = one$embedding)
fit$converged
#> [1] TRUE

# Use the known flat coordinates only to compare the shapes. Allow
# translation, rotation or reflection, and one overall change of scale.
truth <- scale(cbind(theta, height), scale = FALSE)
align <- function(z) {
  z <- scale(z, scale = FALSE)
  s <- svd(crossprod(z, truth))
  z %*% tcrossprod(s$u, s$v) * (sum(s$d) / sum(z^2))
}
maps <- list(
  "Ordinary LTSA" = ordinary$embedding,
  "One update" = one$embedding,
  "Converged" = fit$embedding
)
maps <- lapply(maps, align)

# RMS error relative to the spread of the flat coordinates, in percent.
shape_error <- function(z) sqrt(sum((z - truth)^2) / sum(truth^2))
round(100 * vapply(maps, shape_error, numeric(1)), 2)
#> Ordinary LTSA    One update     Converged 
#>         45.90          3.92          0.45 

# Color by angle and draw the true rectangle with dashed lines.
# Equal axis units make the change in aspect ratio visible.
panels <- c(list("Flat coordinates" = truth), maps)
cols <- hcl.colors(length(theta), "viridis")[rank(theta)]
old <- par(mfrow = c(2, 2), mar = c(1, 1, 3, 1))
for (label in names(panels)) {
  plot(
    panels[[label]], main = label, asp = 1, axes = FALSE,
    xlab = "", ylab = "", xlim = c(-1.8, 1.8), ylim = c(-1.2, 1.2),
    col = cols, pch = 16
  )
  rect(
    -mean(theta), -mean(height), pi - mean(theta), 1 - mean(height), lty = 2
  )
}

par(old)
```
