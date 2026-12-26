# Reproduce the Swiss roll and S-curve in "Diagnosing suspicious LTSA results".
# With flotsam installed, get the data and plotting packages with
# pak::pak(c("jlmelville/snedata", "jlmelville/vizier", "ragg")).
# Use snedata >= 0.1.0 for the unrolled coordinates.
#
# The full run takes several minutes and checks for the solver outcomes in
# the article. These can vary across platforms. To save the figures as well,
# run Sys.setenv(FLOTSAM_NUMERICAL_DIAGNOSTICS_FIGURE_DIR = "figures") first.
# Set FLOTSAM_NUMERICAL_DIAGNOSTICS_SMOKE=true for small fits without figures.

## ---- load-flotsam
library(flotsam)

## ---- roll-size
n_roll <- 20000

## ---- curve-size
n_curve <- 10000

## ---- reproduction-settings
smoke <- tolower(Sys.getenv("FLOTSAM_NUMERICAL_DIAGNOSTICS_SMOKE")) %in%
  c("1", "true", "yes")
figure_directory <- Sys.getenv("FLOTSAM_NUMERICAL_DIAGNOSTICS_FIGURE_DIR")
if (smoke) {
  n_roll <- 500
  n_curve <- 2000
}

r_squared <- function(target, embedding) {
  summary(lm(target ~ embedding))$r.squared
}

check_fit <- function(fit) {
  stopifnot(
    fit$eigen$status != "invalid",
    fit$assembly$component_count == 1L,
    fit$assembly$rank_deficient_count == 0L
  )
}

## ---- roll-fits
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

## ---- roll-checks
roll_summary <- function(fit) {
  check_fit(fit)
  data.frame(
    status = fit$eigen$status,
    converged = fit$eigen$backend$nconv,
    max_residual = max(fit$eigen$residuals),
    height = r_squared(roll$z, fit$embedding)
  )
}
results <- rbind(
  ordinary = roll_summary(ordinary),
  inverse = roll_summary(inverse)
)
print(results)
agreement <- cancor(ordinary$embedding, inverse$embedding)$cor
print(agreement)
stopifnot(all(results$converged == 12), results["inverse", "height"] > 0.99)
if (smoke) {
  stopifnot(min(agreement) > 0.99)
} else {
  third <- inverse$spectral_embedding[, 3]
  stopifnot(
    all(results$status == "warning"),
    results["ordinary", "max_residual"] < 1e-8,
    results["ordinary", "height"] < 0.25,
    abs(cor(ordinary$embedding[, 2], third)) > 0.99,
    max(agreement) > 0.99,
    min(agreement) < 0.01
  )
}

## ---- curve-fits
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

## ---- curve-checks
sheet_summary <- function(fit) {
  check_fit(fit)
  scores <- apply(sheet$intrinsic, 2, r_squared, embedding = fit$embedding)
  data.frame(
    status = fit$eigen$status,
    arc_length = scores[["t"]],
    height = scores[["y"]],
    minimum = min(scores)
  )
}
results <- rbind(narrow = sheet_summary(narrow), wide = sheet_summary(wide))
print(results, digits = 7)
if (smoke) {
  stopifnot(all(results$minimum > 0.95), sheet_summary(strict)$minimum > 0.95)
  message("Reduced smoke checks passed. No figures written.")
} else {
  stopifnot(
    inherits(strict, "error"),
    grepl(
      "failed to converge enough LTSA candidate vectors",
      conditionMessage(strict),
      fixed = TRUE
    ),
    results["narrow", "minimum"] < 0.25,
    results["wide", "minimum"] > 0.99,
    diff(results$minimum) > 0.75
  )
  message(conditionMessage(strict))
  message("Swiss roll and S-curve checks passed.")
}

# Each map has the same physical scale on both axes. Reflect the Swiss roll
# vertically if needed so that the high end of the roll appears at the top.
draw_maps <- function(maps, color, filename) {
  ragg::agg_png(
    file.path(figure_directory, filename),
    width = 820 * length(maps),
    height = 770,
    res = 235
  )
  on.exit(dev.off())
  par(mfrow = c(1, length(maps)), mar = c(0.4, 0.3, 2, 0.3))
  for (label in names(maps)) {
    vizier::embed_plot(
      maps[[label]],
      color,
      title = label,
      fixed_aspect = TRUE,
      show_axes = FALSE,
      num_colors = 256,
      cex = 0.33,
      pch = 16
    )
  }
}

height_up <- function(fit) {
  xy <- fit$embedding
  if (cor(xy[, 2], roll$z) < 0) {
    xy[, 2] <- -xy[, 2]
  }
  xy
}

if (!smoke && nzchar(figure_directory)) {
  dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
  draw_maps(
    list(
      "Ordinary iteration" = height_up(ordinary),
      "Shift-invert" = height_up(inverse)
    ),
    roll$z,
    "swiss-roll-shift-invert.png"
  )
  draw_maps(
    list("6 candidates" = narrow$embedding),
    sheet$meta$color,
    "s-curve-hole-eig-k-6.png"
  )
  draw_maps(
    list("18 candidates" = wide$embedding),
    sheet$meta$color,
    "s-curve-hole-eig-k-18-tol-1e-8.png"
  )
}

versions <- vapply(
  c("flotsam", "snedata", "vizier", "rnndescent", "RSpectra"),
  function(package) as.character(utils::packageVersion(package)),
  character(1)
)
print(versions)
cat("R", as.character(getRversion()), "\n")
