# Changelog

## flotsam 0.2.0

- [`orthogonal_ltsa()`](https://jlmelville.github.io/flotsam/reference/orthogonal_ltsa.md)
  aligns local PCA projections without stretching or shearing them. The
  [bent arch
  example](https://jlmelville.github.io/flotsam/articles/orthogonal-ltsa.html)
  shows how this can recover proportions lost in ordinary LTSA. By
  default,
  [`orthogonal_ltsa()`](https://jlmelville.github.io/flotsam/reference/orthogonal_ltsa.md)
  refines the two-dimensional map from
  [`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md).
  Use `init` to supply your own starting coordinates or `max_iter = 1`
  to try a single update.

## flotsam 0.1.0

This is the first GitHub release of flotsam.

- [`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md) now
  uses `tol = 1e-8` with RSpectra to reduce the risk of missing a
  low-energy direction. Some fits take longer or reach the iteration
  limit. To use the previous tolerance, set
  `eig_method = "rspectra", tol = 1e-6`.
- Use `eig_method = "shift_invert"` to target eigenvalues near zero.
  This can recover directions missed by ordinary iteration, but the
  sparse factorization can use substantially more memory. It runs only
  on request.
- Printing a fit from `output = "result"` now shows its dimensions,
  assembly diagnostics and solver messages. The result is an
  `ltsa_result` list with the same fields. The default output is still
  an embedding matrix.
- flotsam now requires rnndescent 0.3.0 or later. Packages that use
  `<pforr.h>` should list rnndescent in `LinkingTo`. flotsam no longer
  installs a copy of the header.

## flotsam 0.0.0.9004

- Use `include_nn = TRUE` with `output = "result"` to save the neighbor
  indices. Pass `fit$nn_idx` to `nn_method` to reuse the same graph.
- Both neighbor searches now center the data and rescale extreme ranges
  to reduce precision loss. This can change which tied neighbors are
  selected. Supplied graphs are unchanged.
- Normalization detects zero diagonal weights more reliably and reports
  the first affected observation.
- Iterative fits now check for missed directions even when residuals are
  small. If a lower-energy direction is found,
  [`ltsa()`](https://jlmelville.github.io/flotsam/reference/ltsa.md)
  stops by default. With `output = "result"`, it sets `eigen$status` to
  `"invalid"`.
- `eigen$diagnostics` now includes `scaled_boundary_gap` and
  `scaled_spare_residual` for the displayed embedding. An inaccurate
  spare direction makes the gap unavailable (`NA`) and triggers a
  warning.
- Neighbor processing and sparse matrix assembly now use fewer temporary
  allocations.

## flotsam 0.0.0.9003

- `nn_method` now accepts sparse adjacency matrices. Thanks to [David
  Oliver](https://github.com/doliv071) for the suggestion and conversion
  helper ([\#26](https://github.com/jlmelville/flotsam/issues/26)).

## flotsam 0.0.0.9002

- `output = "result"` returns the embedding and diagnostics. Use
  `output = "B"` in place of `ret_B = TRUE` to skip eigenanalysis and
  return the alignment matrix, normalized when `normalize = TRUE`.
- Set `spectral_dim` above `ndim` with `output = "result"` to inspect
  extra modes in `spectral_embedding` and their diagnostics in
  `eigen$spectral`. The displayed embedding still has `ndim` columns.
- The default `eig_method = "auto"` chooses between dense eigenanalysis
  and RSpectra. To tune a solver, name it explicitly, even for small
  inputs. `eigen$method` records the request and `eigen$backend$name`
  the solver used.
- `eig_k` sets the number of candidate eigenvectors. Increase it to try
  a wider span. The solver no longer retries automatically.
- For computed neighbors, the default neighborhood size is now 15 or the
  largest size the data permit, whichever is smaller.
- Use `n_assembly_threads` to select serial or parallel assembly. The
  `copy_max_mib` argument has been removed.
- Fixed local projection errors for nearly constant neighborhoods and
  very small or large input scales.
- Reduced memory use during component counting and assembly. More stages
  of assembly now respond to user interrupts.

## flotsam 0.0.0.9001

- `nn_method` now accepts neighbor indices or an rnndescent result. Omit
  `n_neighbors` to infer the neighborhood size from the supplied graph.
- Added `n_assembly_threads` for parallel assembly and `copy_max_mib` to
  limit the optional row-major copy. Improved assembly for
  high-dimensional inputs.
- Improved iterative eigenanalysis and added warnings for poorly
  separated eigenvectors. Fits could retry automatically when the
  embedding appeared to omit near-zero modes.
- Improved argument validation and solver error messages.

## flotsam 0.0.0.9000

- Added `NEWS.md` to track changes to the package.
