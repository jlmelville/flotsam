# flotsam

Fast LOcal Tangent Space Alignment Method

<!-- badges: start -->
[![R-CMD-check](https://github.com/jlmelville/flotsam/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jlmelville/flotsam/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/jlmelville/flotsam/branch/main/graph/badge.svg)](https://app.codecov.io/gh/jlmelville/flotsam?branch=main)
<!-- badges: end -->

An implementation of the [Local Tangent Space Alignment](https://doi.org/10.1137/S1064827502419154)
method (Zhang & Zha, 2004), a spectral method for dimensionality reduction. It is one of the few
methods that can unroll the "swiss roll" data set and its variants without major distortion. I
consider this implementation "Fast" because of its use of approximate nearest neighbors. Internally
it works with sparse matrices and does not require calculating all eigenvectors, so can scale to
large datasets.

## Installation

``` r
# install.packages("pak")
pak::pak("jlmelville/flotsam")
```

## Input and neighborhoods

`ltsa()` accepts a numeric matrix or a data frame and ignores non-numeric columns.
Each neighborhood must contain at least `ndim + 2` observations. The default is
15 where the sample size permits.

For reproducibility, use `set.seed()` and keep `n_threads = 1`. Approximate
neighbor search uses randomness. The `"irlba"` and `"svdr"` solvers can also
use randomness with exact neighbors. You can supply an index matrix or a
sparse adjacency matrix to `nn_method`. Sparse graphs need the same number of
off-diagonal neighbors in each row.

## Example

``` r
library(flotsam)

# Roll a rectangle into a Swiss roll in three dimensions
set.seed(42)
n <- 1000
max_z <- 10

# phi represents the position along the roll
phi <- stats::runif(n, min = 1.5 * pi, max = 4.5 * pi)
x <- phi * cos(phi)
y <- phi * sin(phi)
z <- stats::runif(n, max = max_z)
swiss_roll <- data.frame(x, y, z)

# View the roll from the side
plot(swiss_roll$x, swiss_roll$y, col = phi)

set.seed(42)
fit <- ltsa(swiss_roll, output = "result", include_nn = TRUE)
fit$assembly$component_count
fit$eigen$status
fit$eigen$messages
if (fit$eigen$status != "invalid") {
  plot(fit$embedding, col = phi)
}
```

<p align="center">
  <img src="man/figures/swiss-roll-before.png" alt="Swiss roll before LTSA" width="45%">
  <img src="man/figures/swiss-roll-after-ltsa.png" alt="Swiss roll after LTSA" width="45%">
</p>

The default `ltsa(swiss_roll)` returns the embedding matrix. The detailed fit
above lets you inspect the graph and the solve. A weak boundary gap means the
next direction found has nearly the same energy as the last one shown. The
warning alone cannot tell you whether the solver missed a direction.
If the map looks bent, compare it with `eig_method = "eig"` on the same graph
when the dataset is small enough. Use an invalid fit for diagnosis only.

To compare ordinary and normalized LTSA on the same graph, reuse `fit$nn_idx`.

``` r
set.seed(42)
normalized <- ltsa(
  swiss_roll,
  nn_method = fit$nn_idx,
  normalize = TRUE,
  output = "result"
)
normalized$eigen$status
```

## Articles

- [How LTSA works](https://jlmelville.github.io/flotsam/articles/ltsa.html)
- [Checking a fit and troubleshooting solver warnings](https://jlmelville.github.io/flotsam/articles/numerical-diagnostics.html)
- [Inspecting a larger spectral block](https://jlmelville.github.io/flotsam/articles/spectral-blocks.html)
- [Comparing ordinary and Jacobi-normalized LTSA](https://jlmelville.github.io/flotsam/articles/ltsa-normalization.html)

## See Also

- [Rdimtools](https://github.com/kisungyou/Rdimtools) also contains an R implementation of LTSA.
- Eigenanalysis is carried out with either [RSpectra](https://cran.r-project.org/package=RSpectra)
or [irlba](https://cran.r-project.org/package=irlba).
- Approximate nearest neighbor analysis via [rnndescent](https://cran.r-project.org/package=rnndescent).

## Further Reading

A fairly arbitrary selection of papers that contained at least one thing I found interesting while
writing this package.

Zhang, Z., & Zha, H. (2004). 
Principal manifolds and nonlinear dimensionality reduction via tangent space alignment.
*SIAM journal on scientific computing*, *26*(1), 313-338.
<https://doi.org/10.1137/S1064827502419154>

Xiang, S., Nie, F., Pan, C., & Zhang, C. (2011).
Regression reformulations of LLE and LTSA with locally linear transformation. 
*IEEE Transactions on Systems, Man, and Cybernetics, Part B (Cybernetics)*, *41*(5), 1250-1262.
<https://doi.org/10.1109/TSMCB.2011.2123886>

Sun, W., Halevy, A., Benedetto, J. J., Czaja, W., Li, W., Liu, C., ... & Wang, R. (2013).
Nonlinear dimensionality reduction via the ENH-LTSA method for hyperspectral image classification.
*IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing*, *7*(2), 375-388.
<https://doi.org/10.1109/JSTARS.2013.2238890>

Hong, D., Yokoya, N., & Zhu, X. X. (2017).
Learning a robust local manifold representation for hyperspectral dimensionality reduction.
*IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing*, *10*(6), 2960-2975.
<https://doi.org/10.1109/JSTARS.2017.2682189>

Zhang, S., Ma, Z., & Tan, H. (2017).
On the Equivalence of HLLE and LTSA.
*IEEE transactions on cybernetics*, *48*(2), 742-753.
<https://doi.org/10.1109/TCYB.2017.2655338>
