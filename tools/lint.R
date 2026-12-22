pin <- read.dcf("DESCRIPTION", fields = "Config/Needs/lint")[[1L]]
if (
  !requireNamespace("lintr", quietly = TRUE) ||
    paste0("lintr@", packageVersion("lintr")) != pin
) {
  stop("Install ", pin, " with pak before linting.")
}
message("Linting with lintr ", packageVersion("lintr"))

# Give object_usage_linter the same helpers as the installed-package tests.
library(flotsam)
library(testthat)
invisible(source_test_helpers(env = globalenv()))
lints <- lintr::lint_package()
print(lints)
quit(status = as.integer(length(lints) > 0L))
