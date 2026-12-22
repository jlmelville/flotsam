#ifndef FLOTSAM_LTSA_PARALLEL_REDUCE_H
#define FLOTSAM_LTSA_PARALLEL_REDUCE_H

#include <algorithm>
#include <cstddef>
#include <vector>

#include <pforr.h>

struct CompactEntry {
  int row;
  double value;
};

using TriangularColumns = std::vector<std::vector<CompactEntry>>;

namespace flotsam_detail {

class ColumnAccumulator {
public:
  explicit ColumnAccumulator(std::size_t n_obs)
      : row_sums(n_obs, 0.0), row_seen(n_obs, -1) {
    touched_rows.reserve(std::min(n_obs, static_cast<std::size_t>(1024)));
  }

  // Each accumulator visits a column once, so its index marks the active rows.
  void add(int col, CompactEntry entry) {
    if (row_seen[entry.row] != col) {
      row_seen[entry.row] = col;
      row_sums[entry.row] = 0.0;
      touched_rows.push_back(entry.row);
    }
    row_sums[entry.row] += entry.value;
  }

  std::vector<CompactEntry> finish() {
    std::sort(touched_rows.begin(), touched_rows.end());
    std::vector<CompactEntry> out;
    out.reserve(touched_rows.size());
    for (const int row : touched_rows) {
      const double value = row_sums[row];
      if (value != 0.0) {
        out.push_back(CompactEntry{row, value});
      }
    }
    touched_rows.clear();
    return out;
  }

private:
  std::vector<double> row_sums;
  std::vector<int> row_seen;
  std::vector<int> touched_rows;
};

struct ColumnReduceWorker {
  const std::vector<std::size_t> *column_starts;
  const std::vector<int> *raw_rows;
  const std::vector<double> *raw_values;
  TriangularColumns *reduced_columns;
  std::vector<ColumnAccumulator> *workspaces;

  void operator()(std::size_t begin, std::size_t end, std::size_t chunk_id) {
    ColumnAccumulator &workspace = (*workspaces)[chunk_id];

    for (std::size_t col = begin; col < end; col++) {
      for (std::size_t pos = (*column_starts)[col];
           pos < (*column_starts)[col + 1]; pos++) {
        workspace.add(static_cast<int>(col),
                      {(*raw_rows)[pos], (*raw_values)[pos]});
      }
      (*reduced_columns)[col] = workspace.finish();
    }
  }
};

inline void reduce_raw_columns_parallel_core(
    const std::vector<std::size_t> &column_starts,
    const std::vector<int> &raw_rows, const std::vector<double> &raw_values,
    TriangularColumns &reduced_columns,
    std::vector<ColumnAccumulator> &workspaces, std::size_t n_threads) {
  ColumnReduceWorker worker{&column_starts, &raw_rows, &raw_values,
                            &reduced_columns, &workspaces};
  pforr::parallel_for_indexed(0, reduced_columns.size(), worker, n_threads, 1);
}

} // namespace flotsam_detail

#endif
