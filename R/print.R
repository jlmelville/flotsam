#' @exportS3Method print ltsa_result
print.ltsa_result <- function(x, ...) {
  assembly <- x$assembly
  eigen <- x$eigen
  solver <- eigen$backend$name
  if (eigen$method != solver) {
    solver <- paste0(solver, " (", eigen$method, ")")
  }

  title <- if (eigen$normalized) "Jacobi-normalized LTSA" else "LTSA"
  cat(
    paste(title, "embedding"),
    paste("  Observations:", nrow(x$embedding)),
    paste("  Dimensions:", ncol(x$embedding)),
    paste("  Neighbors:", assembly$n_neighbors),
    paste("  Connected components:", assembly$component_count),
    paste("  Rank-deficient neighborhoods:", assembly$rank_deficient_count),
    paste("  Eigensolver:", solver),
    c(paste("  Status:", eigen$status), eigen$messages),
    sep = "\n"
  )
  block <- eigen$spectral
  if (!is.null(block)) {
    label <- sprintf(
      "  Retained block (%d modes): %s",
      block$dimension,
      block$status
    )
    cat(c(label, block$messages), sep = "\n")
  }
  invisible(x)
}
