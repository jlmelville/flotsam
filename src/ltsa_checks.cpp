#include "ltsa_internal.h"

std::size_t checked_triplet_count(std::size_t n_obs, std::size_t n_nbrs,
                                  const char *name) {
  if (n_nbrs == 0) {
    cpp11::stop("%s must be positive", name);
  }
  const auto max_size = std::numeric_limits<std::size_t>::max();
  if (n_obs > max_size / n_nbrs || n_obs * n_nbrs > max_size / n_nbrs) {
    cpp11::stop("Too many LTSA triplets to assemble");
  }
  return n_obs * n_nbrs * n_nbrs;
}

void checked_append_output(SparseComponents &out, CompactEntry entry) {
  const auto max_slots =
      std::min({CSC_INT_MAX, out.i.max_size(), out.x.max_size()});
  if (out.i.size() >= max_slots) {
    cpp11::stop("Too many non-zero slots for a dgCMatrix");
  }
  out.i.push_back(entry.row);
  out.x.push_back(entry.value);
}

int checked_lapack_dim(std::size_t value, const char *name) {
  const auto max_int =
      static_cast<std::size_t>(std::numeric_limits<int>::max());
  if (value > max_int) {
    cpp11::stop("%s is too large for LAPACK", name);
  }
  return static_cast<int>(value);
}
