compute_effective_components <- function(weight_idx, n) {
  state <- new.env(parent = emptyenv())
  state$parent <- seq_len(n)
  state$tree_size <- rep.int(1L, n)

  find_root <- function(node) {
    root <- node
    while (state$parent[[root]] != root) {
      root <- state$parent[[root]]
    }
    while (state$parent[[node]] != node) {
      next_node <- state$parent[[node]]
      state$parent[[node]] <- root
      node <- next_node
    }
    root
  }

  union_nodes <- function(left, right) {
    left_root <- find_root(left)
    right_root <- find_root(right)
    if (left_root == right_root) {
      return(invisible(NULL))
    }
    if (state$tree_size[[left_root]] < state$tree_size[[right_root]]) {
      tmp <- left_root
      left_root <- right_root
      right_root <- tmp
    }
    state$parent[[right_root]] <- left_root
    state$tree_size[[left_root]] <-
      state$tree_size[[left_root]] + state$tree_size[[right_root]]
    invisible(NULL)
  }

  for (row in seq_len(nrow(weight_idx))) {
    representative <- weight_idx[[row, 1L]]
    if (ncol(weight_idx) > 1L) {
      for (col in 2:ncol(weight_idx)) {
        union_nodes(representative, weight_idx[[row, col]])
      }
    }
  }

  roots <- vapply(seq_len(n), find_root, integer(1L))
  component_roots <- unique(roots)
  membership <- match(roots, component_roots)
  sizes <- tabulate(membership, nbins = length(component_roots))
  list(
    component_count = as.integer(length(component_roots)),
    component_sizes = as.integer(sizes),
    component_membership = as.integer(membership)
  )
}
