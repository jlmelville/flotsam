# Diagnosing suspicious LTSA results

When an LTSA map looks bent, collapsed, unstable, or unexpectedly
different from another run, first determine which stage supplied the bad
evidence. A neighbor graph can be disconnected, local neighborhoods can
be rank deficient, the eigensolver can be inaccurate, or the requested
dimensions can cut through a poorly separated low-frequency block. Those
cases call for different fixes.

This article gives a question-to-action path through the result object.
See [`?ltsa`](https://jlmelville.github.io/flotsam/reference/ltsa.md)
for the exhaustive argument contract, and see [Exploring LTSA spectral
blocks](https://jlmelville.github.io/flotsam/articles/spectral-blocks.md)
for worked examples of interpreting extra modes.

## Start with the Result Object

Request `output = "result"`, then inspect status and messages before
tuning anything. If the solver returns too few candidates, the call
stops. If you get a result with `status = "invalid"`, use its
coordinates for diagnosis only. This Swiss-roll example uses exact
neighbors and saves the graph for later comparisons.

``` r

set.seed(20260825)
n <- 1000
phi <- stats::runif(n, min = 1.5 * pi, max = 4.5 * pi)
swiss_roll <- data.frame(
  x = phi * cos(phi),
  y = phi * sin(phi),
  z = stats::runif(n, max = 10)
)

set.seed(20260825)
diagnostic_fit <- ltsa(
  swiss_roll,
  ndim = 2,
  n_neighbors = 15,
  nn_method = "exact",
  eig_method = "rspectra",
  eig_k = 16,
  output = "result",
  include_nn = TRUE,
  spectral_dim = 4,
  n_threads = 1,
  n_assembly_threads = 1
)
```

The displayed `ndim` prefix and the retained `spectral_dim` block have
separate status, messages, and boundary gaps. Each gap depends on the
first direction outside that block. If that direction is missing or its
scaled residual exceeds `resid_tol`, the gap is `NA`. Check
`scaled_spare_residual` to distinguish the two cases. The selected
directions can still be accurate.

``` r

data.frame(
  scope = c("displayed", "retained"),
  status = c(
    diagnostic_fit$eigen$status,
    diagnostic_fit$eigen$spectral$status
  ),
  boundary_gap = formatC(
    c(
      diagnostic_fit$eigen$diagnostics$scaled_boundary_gap,
      diagnostic_fit$eigen$spectral$diagnostics$scaled_boundary_gap
    ),
    digits = 4,
    format = "e"
  ),
  max_scaled_residual = formatC(
    c(
      max(diagnostic_fit$eigen$residuals),
      max(diagnostic_fit$eigen$spectral$residuals)
    ),
    digits = 4,
    format = "e"
  )
)
#>       scope  status boundary_gap max_scaled_residual
#> 1 displayed warning   1.2355e-06          2.6147e-15
#> 2  retained warning   2.9753e-05          2.8178e-15

diagnostic_fit$eigen$messages
#> [1] "Weak Ritz boundary gap after the selected block: 1.235e-06 < 1e-04."
diagnostic_fit$eigen$spectral$messages
#> [1] "Weak Ritz boundary gap after the retained block: 2.975e-05 < 1e-04."
```

Now rule out structural problems in the operator.

``` r

data.frame(
  components = diagnostic_fit$assembly$component_count,
  rank_deficient_neighborhoods = diagnostic_fit$assembly$rank_deficient_count,
  minimum_local_rank = diagnostic_fit$assembly$min_local_rank,
  requested_method = diagnostic_fit$eigen$method,
  backend = diagnostic_fit$eigen$backend$name
)
#>   components rank_deficient_neighborhoods minimum_local_rank requested_method
#> 1          1                            0                  2         rspectra
#>    backend
#> 1 rspectra
```

Here the selected scaled residuals are below the default diagnostic
tolerance, the effective-neighborhood graph has one component, and every
local basis has the requested rank. Both statuses instead point to weak
Ritz boundary gaps. The gap compares directions the solver found. It
tells us little about a direction it missed. If the map looks wrong,
compare the fitted span with a dense or tighter solve on the same graph.
If the spans agree, inspect the neighboring modes together, as we can do
here with `spectral_dim = 4`.

## Choose the Next Action from the Signal

| Signal | What it supports | Next action |
|----|----|----|
| Too few converged vectors | The solver could not supply the requested candidates | Increase `maxitr` for RSpectra, try a wider `eig_k`, or use dense `"eig"` on small inputs |
| `status = "invalid"` | The returned span failed an accuracy check | Compare a tighter solve on the same graph or use dense `"eig"` on small inputs |
| Unavailable gap or a large spare residual | The next direction is missing or inaccurate | Increase `eig_k` and check the boundary again |
| Weak displayed gap or `near_zero_block_truncated = TRUE` | The requested prefix is not isolated from adjacent modes | Keep `ndim` fixed, retain adjacent modes with `spectral_dim`, and interpret the span rather than individual coordinates |
| `assembly$component_count > 1` | Effective neighborhoods form disconnected groups | Increase or revise neighborhood construction, or analyze the components separately |
| Positive `rank_deficient_count` | Some neighborhoods cannot support the requested local tangent rank | Inspect repeated or degenerate observations and reconsider `n_neighbors` or `ndim` |
| Clean structural and solver diagnostics, but localized or collapsed coordinates | The estimator or selected span may not match the intended structure | Inspect support, compare ordinary and normalized LTSA on one fixed graph, and verify the scientific target |

Connectedness does not prove that a graph is well coupled, and a small
residual does not prove that a chosen boundary is meaningful. Use each
field to rule in or out its own failure class rather than treating
`status` as a single quality score.

### Keep the Three Dimension Controls Distinct

- `ndim` sets the local tangent rank, changes the LTSA operator, and
  sets the displayed prefix.
- `spectral_dim` retains more nonconstant modes from that fixed
  operator. It is the inspection control for a weak displayed boundary.
- `eig_k` gives the eigensolver and Rayleigh–Ritz step a wider candidate
  span. It can recover a missing candidate direction but does not decide
  how many modes the result retains.

A stricter tolerance cannot separate a genuinely repeated eigenspace.
When `eigen$diagnostics$near_zero_block_truncated` is `TRUE`, individual
coordinates inside the observed near-zero block are not uniquely
identifiable; reason about the subspace instead.

## When a Tighter Solve Also Needs a Wider Candidate Span

This S-curve-with-a-hole example exercises a different failure. It
generates 10,000 points with `snedata`; removing the hole leaves 9,489
observations in this run. We build one self-first 15-neighbor graph with
one thread and reuse it for all three solves. Each solve resets the
eigensolver seed.

In this run:

| Candidate request | Outcome | Minimum latent-coordinate R-squared |
|----|----|---:|
| `eig_k = 6`, `tol = 1e-6` | Warning result with a bent two-dimensional span | 0.046 |
| `eig_k = 6`, `tol = 1e-8` | RSpectra fails with 0 of 6 candidates converged | — |
| `eig_k = 18`, `tol = 1e-8` | Warning result with the expected unrolled span | 0.999999 |

To calculate R-squared, regress each original latent coordinate on the
two embedding coordinates. This measures how well the embedding can
recover that coordinate and is unchanged by sign flips, rotations, or
rescaling. The wider strict result recovers the expected unrolled
geometry; the hole is also visible in the generated figure. Its status
remains `"warning"` because the displayed Ritz boundary is weak, so the
example demonstrates successful geometric recovery without claiming that
the two-mode boundary is strongly isolated.

![Scatterplot of the six-candidate embedding: points form a narrow
V-shaped band, colored smoothly along its length. One latent direction
is largely missed.](figures/s-curve-hole-eig-k-6.png)

Scatterplot of the six-candidate embedding: points form a narrow
V-shaped band, colored smoothly along its length. One latent direction
is largely missed.

![Scatterplot of the eighteen-candidate embedding: points fill a roughly
rectangular sheet with a central vertical hole, colored smoothly across
the sheet.](figures/s-curve-hole-eig-k-18-tol-1e-8.png)

Scatterplot of the eighteen-candidate embedding: points fill a roughly
rectangular sheet with a central vertical hole, colored smoothly across
the sheet.

Here’s the central comparison. Install `snedata` with
`pak::pak("jlmelville/snedata")` and use the same graph for all three
fits. Each neighborhood includes the observation itself and fourteen
other points.

``` r

set.seed(42)
s_curve <- snedata::s_curve_hole(n_samples = 10000)
X <- as.matrix(s_curve[, c("x", "y", "z")])

set.seed(42)
nn <- rnndescent::nnd_knn(X, k = 16, n_threads = 1)
graph <- t(vapply(
  seq_len(nrow(X)),
  function(i) {
    neighbors <- nn$idx[i, order(nn$dist[i, ], nn$idx[i, ])]
    c(i, head(neighbors[neighbors != i], 14))
  },
  integer(15)
))

fit_s_curve <- function(eig_k, tol) {
  set.seed(42)
  flotsam::ltsa(
    X,
    n_neighbors = 15,
    nn_method = graph,
    eig_method = "rspectra",
    eig_k = eig_k,
    tol = tol,
    output = "result"
  )
}
narrow <- fit_s_curve(eig_k = 6, tol = 1e-6)
strict_narrow <- tryCatch(
  fit_s_curve(eig_k = 6, tol = 1e-8),
  error = function(e) e
)
wide <- fit_s_curve(eig_k = 18, tol = 1e-8)

strict_narrow
narrow$eigen$status
wide$eigen$status
plot(narrow$embedding, col = s_curve$color, pch = 16, cex = 0.45)
plot(wide$embedding, col = s_curve$color, pch = 16, cex = 0.45)
```

The exact solver outcome can vary with the software and platform. The
example plots the coordinates; the reported R-squared values above also
use the known latent coordinates of this generated surface.

## Compare Solvers on the Same Graph

If residuals or a convergence failure point to solver accuracy, you can
try a tighter tolerance with RSpectra.

``` r

set.seed(20260825)
strict_fit <- ltsa(
  swiss_roll,
  nn_method = diagnostic_fit$nn_idx,
  spectral_dim = 4,
  eig_method = "rspectra",
  eig_k = 16,
  output = "result",
  tol = 1e-10,
  maxitr = 5000,
  ncv = 40
)
```

Reusing `diagnostic_fit$nn_idx` keeps the neighborhoods fixed. Keep the
row order and `include_self` setting the same when passing indices to
another fit.

By default
[`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md) uses
`tol = 1e-8` whenever it calls RSpectra. The comparison above tightens
that to `1e-10`. This can take longer and can exhaust the iteration
limit. Increasing `maxitr` can allow more vectors to converge, but even
full convergence does not guarantee that the solver found the lowest
modes. A wider request can help, as in the S-curve example.

### When to Try Shift-Invert

Use `eig_method = "shift_invert"` to target eigenvalues near zero with
RSpectra. This can help if ordinary iteration stalls or misses a low
mode. You can choose it on the first call. Here we reuse the saved
neighborhoods so that only the solver changes.

``` r

set.seed(20260825)
inverse_fit <- ltsa(
  swiss_roll,
  nn_method = diagnostic_fit$nn_idx,
  spectral_dim = 4,
  eig_method = "shift_invert",
  eig_k = 16,
  output = "result"
)
inverse_fit$eigen$status
#> [1] "warning"
agreement <- stats::cancor(
  diagnostic_fit$embedding,
  inverse_fit$embedding
)$cor
agreement
#> [1] 1 1
```

Both canonical correlations are close to one, so the two fits agree on
the plane even though the axes can change sign or rotate. The weak gap
warning in `inverse_fit$eigen$messages` persists because the next mode
is close in energy. Inspect the retained block before interpreting
individual axes.

Shift-invert can be much faster when the lowest eigenvalues are tightly
clustered. It first factors the alignment operator with a small negative
shift to avoid the known zero eigenvalue. Depending on how the
neighborhoods connect, the factors can contain many more nonzero entries
than the original matrix. The solve can then take longer or exhaust
available memory, even when the alignment matrix itself fits
comfortably.

Choose shift-invert only if you can accept that cost. `"auto"` never
selects it. If factorization fails or too few candidates converge, the
call stops without retrying.

### Solver Controls

Select the method explicitly to pass these controls through `...`.

- `"rspectra"` and `"shift_invert"` accept `tol`, `maxitr`, and `ncv`.
- `"irlba"` accepts `tol`, `maxit`, and `reorth`.
- `"svdr"` accepts `tol`, `it`, and `extra`.

`resid_tol` and `gap_tol` set the diagnostic thresholds for every
method. `dense_n` and `dense_fraction` apply only to `"auto"`. The
positive shift margin `shift_eps` applies only to `"rspectra"`,
`"irlba"`, and `"svdr"`. Shift-invert sets its own negative shift
internally.

For a small diagnostic case, `eig_method = "eig"` (or its `"eigen"`
alias) computes the full dense eigensystem and provides a useful
eigenvalue or eigenspace reference. It is too expensive for large
datasets, and repeated eigenspaces still make individual eigenvectors
non-unique. For larger problems you can also compare with `"irlba"`.
Treat the randomized `"svdr"` route as experimental.

## Why `eig_k` Can Matter

With `"rspectra"`, `"irlba"`, and `"svdr"`, `flotsam` reflects the
alignment operator as \mu I - B, turning the lowest directions of B into
the largest directions of the shifted operator. This approach was
motivated by practical problems with clustered low eigenvalues and by a
[Spectra discussion](https://github.com/yixuan/spectra/issues/126).

After the candidate solve, a Rayleigh–Ritz step removes the known
constant direction and polishes the requested span. It can resolve mixed
or rotated vectors already present in that span, but it cannot recover
an entirely missing direction. That is why a wider `eig_k` can change a
result even when the requested `ndim` is unchanged.

Even a tiny residual can belong to the wrong eigenpair. When all
candidate directions survive projection or the span contains a near-zero
mode, `flotsam` checks for a better direction using up to `eig_k` input
columns. It removes the constant and the fitted block in solver
coordinates and tests the largest remaining column. If its energy is
clearly below that of the last selected direction, replacing that
direction would improve the fit. This makes the block invalid. Passing
this limited check cannot guarantee that every lower mode was found.

With `eig_method = "auto"`, `flotsam` uses dense
[`base::eigen()`](https://rdrr.io/r/base/eigen.html) when the input is
small or the candidate request is a large fraction of the sample count;
otherwise it uses ordinary RSpectra. `eigen$method` records the
requested policy and `eigen$backend$name` records the backend that
actually ran. For `inverse_fit` these are `"shift_invert"` and
`"rspectra"`. Even on the dense route, `eig_k` bounds the candidate span
passed to Rayleigh–Ritz.

Use `output = "B"` to inspect the operator without running final
eigenanalysis. With `normalize = FALSE` this returns the raw alignment
matrix; with `normalize = TRUE` it returns the normalized operator used
by the generalized estimator.

## Normalization Changes the Estimator

With `normalize = TRUE`, `flotsam` solves

Bv = \lambda Dv, \qquad D = \operatorname{diag}(B),

through the symmetric operator D^{-1/2} B D^{-1/2} and maps the selected
vectors back. Standard LTSA uses ordinary orthogonality and centering;
normalized LTSA uses `D`-weighted constraints. This is a different
estimator, not merely a better-conditioned route to the same
coordinates, and `D` is not ordinary graph degree.

When comparing the two estimators, freeze and reuse the neighbor graph,
reset the solver seed before each fit, and keep thread and solver
settings equal. Then compare both spectral evidence and support.
[Jacobi-Normalized
LTSA](https://jlmelville.github.io/flotsam/articles/ltsa-normalization.md)
explains the Jacobi weighting and compares its visual effects across
several datasets. The [spectral-block
article](https://jlmelville.github.io/flotsam/articles/spectral-blocks.md)
addresses the separate choice of which coordinates to retain and
inspect.

## Threading and Cross-Implementation Checks

`n_threads` controls computed-neighbor search; `n_assembly_threads`
controls construction of the alignment matrix. Serial settings are the
reproducible default. If outer LTSA assembly and the linked linear
algebra library both use multiple threads, they can oversubscribe the
machine. For MKL, one possible shell configuration is:

``` bash
export MKL_THREADING_LAYER=GNU
export MKL_NUM_THREADS=1
```

The scikit-learn LTSA implementation uses exact neighbor-search
strategies and dense eigenanalysis or ARPACK. `flotsam` can instead use
approximate neighbor descent and shifted RSpectra or `irlba` candidate
solves. A cross-implementation comparison is only diagnostic after
matching the input, neighbor graph, requested dimensions, and tolerances
as closely as the interfaces allow; otherwise a difference does not
identify which stage caused it.
