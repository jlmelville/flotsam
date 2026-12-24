# Orthogonal Local Tangent Space Alignment

Suppose we cut an arch out of a sheet of paper and wrap it halfway
around a cylinder. Given the three-dimensional coordinates of 300 points
on the paper, can [Local Tangent Space
Alignment](https://jlmelville.github.io/flotsam/articles/ltsa.md) (LTSA)
flatten it out again?

R code for the arch and the two methods

``` r

library(flotsam)

set.seed(42)
angle <- runif(300, 0, pi)
radius <- runif(300, 1, 2)
u <- radius * cos(angle)
v <- radius * sin(angle)
flat <- cbind(u, v)

# The arch spans half the cylinder.
r <- 8 / (2 * pi)
theta <- u / r
x <- cbind(
  r * sin(theta),
  v,
  r * cos(theta)
)
```

We’ll use the same ordinary LTSA starting map and the same neighborhoods
for both fits.

``` r

start <- ltsa(
  x,
  n_neighbors = 15,
  nn_method = "exact",
  eig_method = "eig",
  output = "result",
  include_nn = TRUE
)
one <- orthogonal_ltsa(
  x,
  nn_method = start$nn_idx,
  init = start$embedding,
  max_iter = 1
)
fit <- orthogonal_ltsa(
  x,
  nn_method = start$nn_idx,
  init = start$embedding
)
```

![The flat arch is twice as wide as it is tall. Ordinary LTSA makes it
slightly taller than it is
wide.](orthogonal-ltsa_files/figure-html/ordinary-1.png)

Well, it’s still an arch. But what happened to the aspect ratio? The
dashed line shows the original outline and the colors run from left to
right on the paper. I’ve lined up the plots allowing just one overall
change of scale per map.

## What’s orthogonal?

In ordinary LTSA it’s the **columns of the embedding**. We also center
each column and give it unit length. That gives us the same variance
along both axes, which is a bit awkward for an arch that’s twice as wide
as it is tall.

In [Appendix A of the LTSA
paper](https://www.math.ucdavis.edu/~saito/data/high-dimensions/LTSA_SISC7.pdf#page=25),
Zhang and Zha move the orthogonality constraint to **the transformation
of each local chart**. A chart is a little map of a neighborhood made by
PCA. Ordinary LTSA lets us stretch or shear each chart to fit the
embedding. Now we can only rotate, reflect and translate it. That
preserves distances and angles within the PCA projection and leaves the
two embedding axes free to have different spreads.

## How do we fit it?

In ordinary LTSA the best affine fit to each chart is a linear
projection. That lets us build a single matrix and use its eigenvectors
as the embedding. Finding the best rotation or reflection is no longer a
linear projection, so we lose that spectral solution. Zhang and Zha
suggest alternating two steps.

1.  Hold the embedding fixed. Rotate or reflect each centered PCA chart
    to fit the corresponding points in the embedding as closely as
    possible.
2.  Hold those rotations and reflections fixed. Use least squares to
    find new positions for all the points and all the chart centers
    together.

That’s one update. Zhang and Zha point out that the sum of squared
alignment errors (the *loss*) decreases monotonically. They leave the
starting map and stopping rule open. By default,
[`orthogonal_ltsa()`](https://jlmelville.github.io/flotsam/reference/orthogonal_ltsa.md)
starts with ordinary LTSA and repeats the two steps until the loss
barely changes.

How does flotsam decide when to stop?

We call the fit converged when two successive losses differ by at most
`tol` (default `1e-8`) times the sum of squared centered PCA scores over
all the charts. If we reach `max_iter` (default 2048) first, `converged`
is `FALSE`.

Here’s the arch after one update (`max_iter = 1`) and at convergence
(115 updates), using the same 15 points in each neighborhood throughout.

![One Orthogonal LTSA update widens the arch, with a few points still
below the ends. At convergence the points closely follow both
semicircles of the original
outline.](orthogonal-ltsa_files/figure-html/orthogonal-1.png)

The sampled arch is 1.96 times as wide as it is tall. Ordinary LTSA
gives us 0.92. One update gets us to 1.74 and we end up at 1.95. Here,
preserving distances in the local PCA charts has given us back the
proportions of the whole arch.
