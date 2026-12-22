#include "ltsa_internal.h"

TripletAssemblyBuilder::TripletAssemblyBuilder(
    std::size_t n_obs, const cpp11::integers &transposed_neighbor_indices,
    std::size_t n_neighbors)
    : columns_(n_obs) {
  // Each neighborhood has distinct indices, so a column receives at most
  // k entries per observation. Its count fits within the n*k input graph.
  std::vector<std::size_t> counts(n_obs);
  std::vector<int> neighbor_indices(n_neighbors);

  for (std::size_t obs = 0; obs < n_obs; obs++) {
    if (obs % 64 == 0) {
      cpp11::check_user_interrupt();
    }
    const std::size_t offset = obs * n_neighbors;
    fill_flat_neighbors_zero_based(transposed_neighbor_indices, offset,
                                   neighbor_indices);

    for (std::size_t local_col = 0; local_col < n_neighbors; local_col++) {
      for (std::size_t local_row = 0; local_row <= local_col; local_row++) {
        const int col =
            std::max(neighbor_indices[local_row], neighbor_indices[local_col]);
        counts[col]++;
      }
    }
  }

  for (std::size_t col = 0; col < n_obs; col++) {
    columns_[col].reserve(counts[col]);
  }
}

void TripletAssemblyBuilder::append_neighborhood(
    const std::vector<int> &neighbor_indices,
    const std::vector<double> &weights) {
  const std::size_t n_neighbors = neighbor_indices.size();
  for (std::size_t local_col = 0; local_col < n_neighbors; local_col++) {
    for (std::size_t local_row = 0; local_row <= local_col; local_row++) {
      const int global_row = neighbor_indices[local_row];
      const int global_col = neighbor_indices[local_col];
      const int row = std::min(global_row, global_col);
      const int col = std::max(global_row, global_col);
      const double value = weights[local_col * n_neighbors + local_row];
      columns_[col].push_back(CompactEntry{row, value});
    }
  }
}

TriangularColumns TripletAssemblyBuilder::reduce_columns() {
  flotsam_detail::ColumnAccumulator accumulator(columns_.size());
  for (std::size_t col = 0; col < columns_.size(); col++) {
    if (col % 64 == 0) {
      cpp11::check_user_interrupt();
    }
    for (const auto &entry : columns_[col]) {
      accumulator.add(static_cast<int>(col), entry);
    }
    columns_[col] = accumulator.finish();
  }
  return std::move(columns_);
}
