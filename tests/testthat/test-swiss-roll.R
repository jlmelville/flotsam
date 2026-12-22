swiss_roll_fixture <- function(n, seed) {
  set.seed(seed)
  phi <- stats::runif(n, min = 1.5 * pi, max = 4.5 * pi)
  X <- data.frame(
    x = phi * cos(phi),
    y = phi * sin(phi),
    z = stats::runif(n, max = 10)
  )
  list(X = X, truth = cbind(phi = phi, z = X$z))
}

test_that("the default solve recovers the lowest nonconstant Swiss roll span", {
  roll <- swiss_roll_fixture(1000L, seed = 4)
  fit <- ltsa(
    roll$X,
    nn_method = "exact",
    output = "result",
    include_nn = TRUE,
    include_B = TRUE
  )
  reference <- ltsa(
    roll$X,
    nn_method = fit$nn_idx,
    eig_method = "eig",
    output = "result",
    include_B = TRUE
  )

  expect_identical(fit$B, reference$B)
  expect_true(fit$eigen$status %in% c("ok", "warning"))
  expect_same_subspace(fit$embedding, reference$embedding, tolerance = 1e-3)
})

test_that("the default fit recovers both coordinates on a larger Swiss roll", {
  roll <- swiss_roll_fixture(2000L, seed = 42)
  set.seed(42)
  fit <- ltsa(roll$X, output = "result")

  expect_true(fit$eigen$status %in% c("ok", "warning"))
  agreement <- stats::cancor(fit$embedding, roll$truth)$cor
  expect_gt(min(agreement)^2, 0.95)
})

test_that("too few converged candidates stop both public output modes", {
  roll <- swiss_roll_fixture(500L, seed = 4)
  for (output in c("embedding", "result")) {
    expect_error(
      suppressWarnings(ltsa(
        roll$X,
        nn_method = "exact",
        eig_method = "rspectra",
        ncv = 20L,
        maxitr = 20L,
        output = output
      )),
      "RSpectra failed to converge enough LTSA candidate vectors"
    )
  }
})

test_that("explicit RSpectra path unfolds a Swiss roll", {
  roll <- swiss_roll_fixture(500L, seed = 42)
  swiss_embedding <- NULL
  expect_warning(
    swiss_embedding <- ltsa(
      roll$X,
      nn_method = "exact",
      eig_method = "rspectra",
      n_threads = 0
    ),
    "LTSA eigenanalysis status is warning:.*Weak Ritz boundary gap"
  )

  agreement <- stats::cancor(scale(swiss_embedding), scale(roll$truth))$cor

  expect_gt(min(agreement), 0.95)
})
