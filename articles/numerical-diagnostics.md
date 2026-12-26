# Diagnosing suspicious LTSA results

Here are two
[LTSA](https://jlmelville.github.io/flotsam/articles/ltsa.md) embeddings
of the same 20,000 points on a Swiss roll. We use the same neighborhoods
of 15 points (including the point itself) in both cases. The color tells
you how high up the roll each point is, from purple at the bottom to
yellow at the top.

![Two scatterplots of the Swiss roll. Ordinary iteration bends the sheet
into an arch. With shift-invert the sheet is rectangular, with purple
along the bottom and yellow along the
top.](figures/swiss-roll-shift-invert.png)

In both cases RSpectra reported that all 12 requested eigenvectors had
converged. Both fits gave a warning about a small gap between
eigenvalues. So how did we end up with such different results?

Once we set aside the constant eigenvector, we want the two eigenvectors
with the smallest eigenvalues. Ordinary iteration missed a direction.
Its first coordinate mixes the first two eigenvectors found by
shift-invert. Its second coordinate matches the **third** almost
perfectly, apart from a change of sign.

The largest scaled residual on the left was only 8.2 \times 10^{-11}.
The residual measures how well a vector satisfies the eigenvalue
equation. It can’t tell us whether we skipped an eigenvector with a
smaller eigenvalue.

At the top of the arch, points from the bottom of the roll sit right
next to points from the top. On the right we can read off the height
almost exactly. Regressing height on the two embedding coordinates gives
an R-squared of 0.097 on the left and over 0.9999 on the right.

Check the Swiss roll in R

We keep three directions from shift-invert and reuse the same neighbors
for ordinary iteration. We even give ordinary iteration a larger search
space than usual (`ncv = 80` instead of 58). This can take several
minutes and results vary by platform.

``` r

library(flotsam)
n_roll <- 20000
set.seed(42)
roll <- snedata::swiss_roll(n_roll)
set.seed(42)
inverse <- ltsa(
  roll,
  eig_method = "shift_invert",
  spectral_dim = 3,
  output = "result",
  include_nn = TRUE
)
set.seed(42)
ordinary <- ltsa(
  roll,
  nn_method = inverse$nn_idx,
  eig_method = "rspectra",
  ncv = 80,
  output = "result"
)
round(abs(cor(ordinary$embedding, inverse$spectral_embedding)), 6)
```

Read across the second row. In this run the largest absolute correlation
was 0.999994, in **column 3**. To plot the maps, color the points by
height (`roll$z`).

``` r

old <- par(mfrow = c(1, 2))
vizier::embed_plot(ordinary$embedding, roll$z, fixed_aspect = TRUE)
vizier::embed_plot(inverse$embedding, roll$z, fixed_aspect = TRUE)
par(old)
```

[Download the R
script](https://jlmelville.github.io/flotsam/articles/numerical-diagnostics-reproduction.R)
to reproduce the figures and numerical checks for the Swiss roll and the
S-curve below. Install the helpers with
`pak::pak(c("jlmelville/snedata", "jlmelville/vizier", "ragg"))`.

Usually we don’t know what the embedding should look like. How can we
tell whether the eigensolver missed a direction? The most useful
comparison is to [try a different solver on the same
graph](#when-to-try-shift-invert). First check that the neighborhoods
themselves make sense.

## Start with the Result Object

Request `output = "result"` and print the fit to see the component
count, local rank problems and solver messages. If the solver returns
too few candidates, the call stops. If it returns a result with
`eigen$status = "invalid"`, use the coordinates for diagnosis only.
Let’s try a smaller Swiss roll with exact neighbors and save the graph.

``` r

set.seed(20260825)
swiss_roll <- snedata::swiss_roll(1000)

set.seed(20260825)
diagnostic_fit <- ltsa(
  swiss_roll,
  nn_method = "exact",
  eig_method = "rspectra",
  eig_k = 16,
  output = "result",
  include_nn = TRUE,
  spectral_dim = 4
)
diagnostic_fit
#> LTSA embedding
#>   Observations: 1000
#>   Dimensions: 2
#>   Neighbors: 15
#>   Connected components: 1
#>   Rank-deficient neighborhoods: 0
#>   Eigensolver: rspectra
#>   Status: warning
#> Weak Ritz boundary gap after the selected block: 1.235e-06 < 1e-04.
#>   Retained block (4 modes): warning
#> Weak Ritz boundary gap after the retained block: 2.975e-05 < 1e-04.
```

We’ve asked for two coordinates and kept four. The warnings tell us the
gaps after the second and fourth eigenvalues are both small. How
accurate are the eigenvectors we did find?

``` r

displayed <- diagnostic_fit$eigen
retained <- displayed$spectral
max(displayed$residuals)
#> [1] 2.614719e-15
max(retained$residuals)
#> [1] 2.817818e-15
```

Both residuals are small. A gap compares directions the solver found. It
tells us little about a direction it missed. If
`displayed$diagnostics$scaled_boundary_gap` is `NA`, the solver either
ran out of directions or the next one was inaccurate. Check
`displayed$diagnostics$scaled_spare_residual` to see which happened.

## What to Try Next

| What you see | What to try |
|----|----|
| `assembly$component_count > 1` | The graph is disconnected. Revise the neighborhoods or analyze the components separately. |
| Positive `rank_deficient_count` | Check for repeated points and reconsider `n_neighbors` or `ndim`. |
| Too few converged vectors | Increase `maxitr` for RSpectra or try [shift-invert](#when-to-try-shift-invert) if memory permits. |
| `status = "invalid"` | The fit failed an accuracy check. Try a tighter solve on the same graph or dense `"eig"` on small inputs. |
| Unexpected bend or collapse despite convergence | Check for a missed eigenvector. Try [shift-invert](#when-to-try-shift-invert) or a tighter solve on the same graph. |
| Unavailable gap or a large spare residual | Increase `eig_k` to look for an accurate eigenvector just beyond the requested ones. |
| Weak gap or `near_zero_block_truncated = TRUE` | Keep `ndim` fixed and use `spectral_dim` to inspect adjacent modes together. |
| Solvers agree but the map still looks wrong | Check for shortcuts in the graph and inspect [which points dominate the map](https://jlmelville.github.io/flotsam/articles/spectral-blocks.md). |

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

## When a Tighter Solve Also Needs More Candidates

What happens if we just tighten the tolerance? Here’s an S-curve with a
hole in it. We started with 10,000 points and removed the ones inside
the hole, leaving 9,489. We used the same 15 neighbors for all three
fits.

| Candidates (`eig_k`) | Tolerance (`tol`) | What happened |
|---:|---:|----|
| 6 | `1e-6` | The sheet bent into an arch. |
| 6 | `1e-8` | None of the six candidates converged. |
| 18 | `1e-8` | The sheet opened out and we could see the hole. |

![Six candidates. The S-curve forms an arch with no visible
hole.](figures/s-curve-hole-eig-k-6.png)![Eighteen candidates. The
S-curve opens into a sheet with a hole in the
middle.](figures/s-curve-hole-eig-k-18-tol-1e-8.png)

This time the colors show distance along the curve. They change smoothly
in both maps. The difference is how much of the sheet’s height we can
recover. Regressing height on the two coordinates gave an R-squared of
0.046 on the left and 0.999999 on the right. Both fits still gave a weak
gap warning.

Try the three S-curve fits

With `snedata` 0.1.0 or later, `sheet$data` contains the
three-dimensional observations and `sheet$intrinsic` gives the two
coordinates of the flat sheet. We can check the result against the
latter.

``` r

library(flotsam)
n_curve <- 10000
set.seed(42)
sheet <- snedata::s_curve_hole(n_curve, as = "list")

fit_sheet <- function(k, tol, graph = "nnd") {
  set.seed(42)
  ltsa(
    sheet$data,
    nn_method = graph,
    eig_method = "rspectra",
    eig_k = k,
    tol = tol,
    output = "result",
    include_nn = TRUE
  )
}

narrow <- fit_sheet(6, 1e-6)
strict <- tryCatch(fit_sheet(6, 1e-8, narrow$nn_idx), error = identity)
wide <- fit_sheet(18, 1e-8, narrow$nn_idx)
```

``` r

strict
height <- sheet$intrinsic[, "y"]
summary(lm(height ~ narrow$embedding))$r.squared
summary(lm(height ~ wide$embedding))$r.squared
```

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

## When to Try Shift-Invert

Try `eig_method = "shift_invert"` if ordinary iteration stalls or if you
suspect it missed a low eigenvector, even when the residuals are small.
You can also choose it on the first call. `"auto"` never selects it.

Shift-invert targets eigenvalues close to zero. It can be much faster
when the lowest eigenvalues are tightly clustered. The catch is memory.
Depending on how the neighborhoods connect, factoring a shifted copy of
the alignment matrix can take much more memory than storing the matrix
itself. If memory is tight, try a stricter tolerance first.

Let’s go back to the 1,000-point Swiss roll. How similar are the two
embeddings if we allow for a change of sign or a rotation of the axes?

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

Look at the **smaller** canonical correlation. On the 20,000-point roll
the first was almost one and the second was close to zero. The fits
agreed on one direction and almost completely disagreed on the other. As
a check, ordinary iteration with `tol = 1e-10`, `maxitr = 3000` and the
default `ncv` recovered the same plane as shift-invert on that graph.

Here both are close to one. The two fits agree on the plane, even though
the weak gap warning persists. If the map still looks wrong, check
whether the neighborhoods connect points that should be far apart and
inspect the [neighboring
eigenvectors](https://jlmelville.github.io/flotsam/articles/spectral-blocks.md).
A more accurate solve can’t recover a direction that LTSA itself leaves
out.

### Solver Controls

Select the method explicitly to pass these controls through `...`. See
[`?ltsa`](https://jlmelville.github.io/flotsam/reference/ltsa.md) for
the full list of arguments. If factorization fails or too few candidates
converge, the call stops without retrying.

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
