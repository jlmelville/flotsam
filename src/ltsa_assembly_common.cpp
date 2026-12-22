#include "ltsa_internal.h"

SparseComponents finalize_triangular_columns(const TriangularColumns &columns) {
  const std::size_t n_obs = columns.size();
  SparseComponents out;
  out.p.resize(n_obs + 1);
  std::vector<std::size_t> next(n_obs);
  for (std::size_t col = 0; col < n_obs; col++) {
    if (col % 64 == 0) {
      cpp11::check_user_interrupt();
    }
    next[col] += columns[col].size();
    for (const auto &entry : columns[col]) {
      if (entry.row != static_cast<int>(col)) {
        ++next[entry.row];
      }
    }
  }

  // Only reduced nonzeros and their mirrors occupy dgCMatrix slots.
  // The column pointers must fit in R integers.
  constexpr std::size_t max_slots = std::numeric_limits<int>::max();
  std::size_t total = 0;
  for (std::size_t col = 0; col < n_obs; col++) {
    const std::size_t count = next[col];
    if (count > max_slots - total) {
      cpp11::stop("Too many non-zero slots for a dgCMatrix");
    }
    next[col] = total;
    total += count;
    out.p[col + 1] = static_cast<int>(total);
  }
  out.i.resize(total);
  out.x.resize(total);

  // Reduction sorted the unique rows <= col. Mirrored rows > col arrive
  // afterwards in increasing order as we visit the remaining columns.
  for (std::size_t col = 0; col < n_obs; col++) {
    if (col % 64 == 0) {
      cpp11::check_user_interrupt();
    }
    for (const auto &entry : columns[col]) {
      const auto pos = next[col]++;
      out.i[pos] = entry.row;
      out.x[pos] = entry.value;
      if (entry.row != static_cast<int>(col)) {
        const auto mirror = next[entry.row]++;
        out.i[mirror] = static_cast<int>(col);
        out.x[mirror] = entry.value;
      }
    }
  }
  return out;
}
