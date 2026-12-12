#include "ltsa_internal.h"

namespace {

struct ParallelLocalWeightsWorkspace {
  ParallelLocalWeightsWorkspace(std::size_t n_nbrs, std::size_t n_features,
                                int ndim, bool use_svd, bool use_row_major)
      : route_svd(use_svd) {
    if (use_svd) {
      svd =
          std::make_unique<SvdLocalWeightsWorkspace>(n_nbrs, n_features, ndim);
    } else {
      gram = std::make_unique<GramLocalWeightsWorkspace>(n_nbrs, n_features,
                                                         ndim, use_row_major);
    }
  }

  std::vector<int> &neighbor_indices() {
    return route_svd ? svd->neighbor_indices : gram->neighbor_indices;
  }

  const std::vector<double> &weights() const {
    return route_svd ? svd->weights : gram->weights;
  }

  bool route_svd;
  std::unique_ptr<SvdLocalWeightsWorkspace> svd;
  std::unique_ptr<GramLocalWeightsWorkspace> gram;
};

struct ParallelWorkerDiagnostics {
  int rank_deficient_count = 0;
  int min_local_rank = std::numeric_limits<int>::max();
  int failed_step = 0;
  int failed_info = 0;
  int failed_obs = -1;
  LocalWeightsComputationStatus computation_status =
      LOCAL_WEIGHTS_COMPUTATION_OK;
};

struct TriangularSlotPlan {
  std::vector<std::size_t> column_starts;
  std::vector<std::size_t> column_counts;
  std::vector<std::size_t> slot_offsets;
};

int compute_parallel_local_weights(const double *x_data, std::size_t n_obs,
                                   ParallelLocalWeightsWorkspace &workspace,
                                   const std::vector<double> *row_major,
                                   int ndim,
                                   ParallelWorkerDiagnostics &diagnostics,
                                   std::size_t obs, int &rank) {
  rank = 0;
  int info = 0;
  if (workspace.route_svd) {
    info = compute_local_weights_svd_workspace(
        x_data, n_obs, *workspace.svd, rank, diagnostics.computation_status);
  } else {
    info = compute_local_weights_gram_workspace(x_data, n_obs, *workspace.gram,
                                                row_major, rank,
                                                diagnostics.computation_status);
  }

  if (diagnostics.computation_status != LOCAL_WEIGHTS_COMPUTATION_OK) {
    diagnostics.failed_obs = static_cast<int>(obs + 1);
    return diagnostics.computation_status;
  }

  if (info != 0) {
    diagnostics.failed_step = workspace.route_svd ? 1 : 2;
    diagnostics.failed_info = info;
    diagnostics.failed_obs = static_cast<int>(obs + 1);
    return info;
  }

  if (rank < ndim) {
    diagnostics.rank_deficient_count++;
    diagnostics.min_local_rank = std::min(diagnostics.min_local_rank, rank);
  }
  return 0;
}

template <typename T>
void checked_resize_vector(std::vector<T> &out, std::size_t n,
                           const char *name) {
  checked_vector_size<T>(n, name);
  try {
    out.resize(n);
  } catch (const std::bad_alloc &) {
    cpp11::stop("Unable to allocate %s", name);
  } catch (const std::length_error &) {
    cpp11::stop("%s is too large", name);
  }
}

TriangularSlotPlan assign_triangular_two_pass_slots_flat(const int *value_ptr,
                                                         std::size_t n_obs,
                                                         std::size_t n_nbrs) {
  checked_triplet_count(n_obs, n_nbrs, "value_n_nbrs");

  TriangularSlotPlan plan;
  const std::size_t tri_count = triangular_pair_count(n_nbrs);
  plan.column_counts.assign(
      checked_vector_size<std::size_t>(n_obs, "triangular LTSA column counts"),
      0);
  checked_resize_vector(
      plan.slot_offsets,
      checked_size_mul(n_obs, tri_count,
                       "Too many triangular LTSA slot offsets"),
      "triangular LTSA slot offsets");

  std::vector<int> neighbor_indices(
      checked_vector_size<int>(n_nbrs, "parallel LTSA neighborhood indices"));
  for (std::size_t obs = 0; obs < n_obs; obs++) {
    if (obs % 64 == 0) {
      cpp11::check_user_interrupt();
    }
    const std::size_t offset = obs * n_nbrs;

    for (std::size_t local = 0; local < n_nbrs; local++) {
      const int idx =
          checked_zero_based_neighbor_index(value_ptr[offset + local], n_obs);
      neighbor_indices[local] = idx;
    }

    const std::size_t obs_tri_offset = obs * tri_count;
    for (std::size_t local_col = 0; local_col < n_nbrs; local_col++) {
      for (std::size_t local_row = 0; local_row <= local_col; local_row++) {
        const int global_row = neighbor_indices[local_row];
        const int global_col = neighbor_indices[local_col];
        const int col = std::max(global_row, global_col);
        const std::size_t pair_offset =
            obs_tri_offset + triangular_pair_offset(local_col, local_row);
        plan.slot_offsets[pair_offset] = plan.column_counts[col];
        plan.column_counts[col] =
            checked_size_add(plan.column_counts[col], 1,
                             "Too many triangular LTSA contributions to stage");
      }
    }
  }

  plan.column_starts.assign(
      checked_vector_size<std::size_t>(
          checked_size_add(n_obs, 1, "Too many triangular LTSA column starts"),
          "triangular LTSA column starts"),
      0);
  for (std::size_t col = 0; col < n_obs; col++) {
    if (col % 64 == 0) {
      cpp11::check_user_interrupt();
    }
    plan.column_starts[col + 1] =
        checked_size_add(plan.column_starts[col], plan.column_counts[col],
                         "Too many triangular LTSA contributions to stage");
  }
  return plan;
}

struct ParallelTriangularFillWorker {
  const double *x_data;
  const std::vector<double> *row_major;
  const int *value_ptr;
  std::size_t n_obs;
  std::size_t n_nbrs;
  std::size_t tri_count;
  int ndim;
  const std::vector<std::size_t> *column_starts;
  const std::vector<std::size_t> *slot_offsets;
  std::vector<int> *raw_rows;
  std::vector<double> *raw_values;
  std::vector<ParallelLocalWeightsWorkspace> *workspaces;
  std::vector<ParallelWorkerDiagnostics> *diagnostics;

  void operator()(std::size_t begin, std::size_t end, std::size_t chunk_id) {
    ParallelLocalWeightsWorkspace &workspace = (*workspaces)[chunk_id];
    ParallelWorkerDiagnostics &worker_diagnostics = (*diagnostics)[chunk_id];
    std::vector<int> &neighbor_indices = workspace.neighbor_indices();
    const std::vector<double> &weights = workspace.weights();

    for (std::size_t obs = begin; obs < end; obs++) {
      const std::size_t offset = obs * n_nbrs;
      fill_flat_neighbors_zero_based(value_ptr, offset, neighbor_indices);
      int local_rank = 0;
      if (compute_parallel_local_weights(x_data, n_obs, workspace, row_major,
                                         ndim, worker_diagnostics, obs,
                                         local_rank) != 0) {
        break;
      }

      const std::size_t obs_tri_offset = obs * tri_count;
      for (std::size_t local_col = 0; local_col < n_nbrs; local_col++) {
        for (std::size_t local_row = 0; local_row <= local_col; local_row++) {
          const int global_row = neighbor_indices[local_row];
          const int global_col = neighbor_indices[local_col];
          const int row = std::min(global_row, global_col);
          const int col = std::max(global_row, global_col);
          const std::size_t pair_offset =
              obs_tri_offset + triangular_pair_offset(local_col, local_row);
          const std::size_t pos =
              (*column_starts)[col] + (*slot_offsets)[pair_offset];
          (*raw_rows)[pos] = row;
          (*raw_values)[pos] = weights[local_col * n_nbrs + local_row];
        }
      }
    }
  }
};

std::vector<std::vector<CompactEntry>>
reduce_raw_columns_parallel(const std::vector<std::size_t> &column_starts,
                            const std::vector<std::size_t> &column_counts,
                            const std::vector<int> &raw_rows,
                            const std::vector<double> &raw_values,
                            std::size_t n_obs, std::size_t n_threads) {
  checked_vector_size<CompactEntry>(n_obs, "parallel LTSA reduced column");
  std::vector<pforr::IndexRange> ranges =
      pforr::split_input_range(pforr::IndexRange(0, n_obs), n_threads, 1);
  std::vector<std::vector<CompactEntry>> reduced_columns(
      checked_vector_size<std::vector<CompactEntry>>(
          n_obs, "parallel LTSA reduced column containers"));
  checked_vector_size<double>(n_obs, "parallel LTSA reduction row sums");
  checked_vector_size<int>(n_obs, "parallel LTSA reduction row markers");
  checked_vector_size<int>(std::min(n_obs, static_cast<std::size_t>(1024)),
                           "parallel LTSA reduction touched rows");
  std::vector<flotsam_detail::ParallelReduceWorkspace> workspaces;
  workspaces.reserve(
      checked_vector_size<flotsam_detail::ParallelReduceWorkspace>(
          ranges.size(), "parallel LTSA reduction workspaces"));
  for (std::size_t chunk = 0; chunk < ranges.size(); chunk++) {
    workspaces.emplace_back(n_obs);
  }

  flotsam_detail::reduce_raw_columns_parallel_core(
      column_starts, column_counts, raw_rows, raw_values, reduced_columns,
      workspaces, n_threads);
  cpp11::check_user_interrupt();
  return reduced_columns;
}

SparseComponents finalize_triangular_columns(
    const std::vector<std::vector<CompactEntry>> &columns) {
  const std::size_t n_obs = columns.size();
  SparseComponents out;
  checked_resize_vector(out.p, n_obs + 1, "parallel LTSA column pointers");
  std::vector<std::size_t> next(
      checked_vector_size<std::size_t>(n_obs, "parallel LTSA column counts"),
      0);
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

  std::size_t total = 0;
  for (std::size_t col = 0; col < n_obs; col++) {
    const std::size_t count = next[col];
    if (count > CSC_INT_MAX - total) {
      cpp11::stop("Too many non-zero slots for a dgCMatrix");
    }
    next[col] = total;
    total += count;
    out.p[col + 1] = static_cast<int>(total);
  }
  checked_resize_vector(out.i, total, "parallel LTSA row indices");
  checked_resize_vector(out.x, total, "parallel LTSA values");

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

ParallelWorkerDiagnostics combine_worker_diagnostics(
    const std::vector<ParallelWorkerDiagnostics> &diagnostics, int ndim) {
  ParallelWorkerDiagnostics out;
  for (const ParallelWorkerDiagnostics &worker : diagnostics) {
    out.rank_deficient_count += worker.rank_deficient_count;
    out.min_local_rank = std::min(out.min_local_rank, worker.min_local_rank);
  }
  if (out.min_local_rank == std::numeric_limits<int>::max()) {
    out.min_local_rank = ndim;
  }
  return out;
}

void stop_on_parallel_worker_failure(
    const std::vector<ParallelWorkerDiagnostics> &diagnostics) {
  for (std::size_t worker = 0; worker < diagnostics.size(); worker++) {
    const ParallelWorkerDiagnostics &current = diagnostics[worker];
    if (current.computation_status != LOCAL_WEIGHTS_COMPUTATION_OK) {
      stop_local_weights_computation(current.computation_status,
                                     current.failed_obs);
    }
    if (current.failed_step != 0) {
      const char *routine = current.failed_step == 1 ? "dgesdd" : "dsyev";
      cpp11::stop("LAPACK %s failed in LTSA assembly worker %d at neighborhood "
                  "%d with info = %d",
                  routine, static_cast<int>(worker + 1), current.failed_obs,
                  current.failed_info);
    }
  }
}

std::vector<std::vector<CompactEntry>> assemble_triangular_columns(
    const cpp11::doubles_matrix<> &x, const int *value_ptr,
    std::size_t n_neighbors, int ndim,
    std::vector<ParallelWorkerDiagnostics> &worker_diagnostics) {
  const auto n_obs = static_cast<std::size_t>(x.nrow());
  const std::size_t effective_threads = worker_diagnostics.size();
  TriangularSlotPlan slot_plan =
      assign_triangular_two_pass_slots_flat(value_ptr, n_obs, n_neighbors);

  const std::size_t raw_count = slot_plan.column_starts[n_obs];
  std::vector<int> raw_rows;
  std::vector<double> raw_values;
  checked_resize_vector(raw_rows, raw_count, "raw LTSA row buffer");
  checked_resize_vector(raw_values, raw_count, "raw LTSA value buffer");

  {
    const auto offsets = std::move(slot_plan.slot_offsets);
    const bool use_svd_route =
        static_cast<std::size_t>(x.ncol()) <= n_neighbors;
    const double *x_data = REAL(x.data());
    std::vector<double> row_major_x;
    const std::vector<double> *row_major_ptr = nullptr;
    if (!use_svd_route && row_major_copy_within_limit(x)) {
      try {
        make_row_major_copy(x_data, n_obs, static_cast<std::size_t>(x.ncol()),
                            row_major_x);
        row_major_ptr = &row_major_x;
      } catch (const std::bad_alloc &) {
        row_major_x.clear();
      } catch (const std::length_error &) {
        row_major_x.clear();
      }
    }

    std::vector<ParallelLocalWeightsWorkspace> workspaces;
    workspaces.reserve(checked_vector_size<ParallelLocalWeightsWorkspace>(
        effective_threads, "parallel LTSA worker workspaces"));
    for (std::size_t chunk = 0; chunk < effective_threads; chunk++) {
      workspaces.emplace_back(n_neighbors, static_cast<std::size_t>(x.ncol()),
                              ndim, use_svd_route, row_major_ptr != nullptr);
    }

    ParallelTriangularFillWorker worker{x_data,
                                        row_major_ptr,
                                        value_ptr,
                                        n_obs,
                                        n_neighbors,
                                        triangular_pair_count(n_neighbors),
                                        ndim,
                                        &slot_plan.column_starts,
                                        &offsets,
                                        &raw_rows,
                                        &raw_values,
                                        &workspaces,
                                        &worker_diagnostics};

    pforr::parallel_for_indexed(0, n_obs, worker, effective_threads, 1);
    cpp11::check_user_interrupt();
    stop_on_parallel_worker_failure(worker_diagnostics);
  }
  return reduce_raw_columns_parallel(slot_plan.column_starts,
                                     slot_plan.column_counts, raw_rows,
                                     raw_values, n_obs, effective_threads);
}

} // namespace

[[cpp11::register]] cpp11::list assemble_local_weights_parallel(
    const cpp11::doubles_matrix<> &x,
    const cpp11::integers &transposed_neighbor_indices, std::size_t n_neighbors,
    int ndim, int requested_threads) {
  checked_ndim(ndim);
  if (requested_threads < 1) {
    cpp11::stop("n_assembly_threads must be positive");
  }
  if (transposed_neighbor_indices.size() == 0 || n_neighbors == 0) {
    cpp11::stop("Value neighborhoods must not be empty");
  }
  if (transposed_neighbor_indices.size() % n_neighbors != 0) {
    cpp11::stop("Inconsistent value neighborhood dimensions");
  }

  const std::size_t n_obs = transposed_neighbor_indices.size() / n_neighbors;
  if (static_cast<std::size_t>(x.nrow()) != n_obs) {
    cpp11::stop("Inconsistent input and neighborhood dimensions");
  }
  if (x.ncol() == 0) {
    cpp11::stop("X must contain at least one column");
  }

  if (n_obs >= CSC_INT_MAX) {
    cpp11::stop("Too many observations for a dgCMatrix");
  }

  const int *value_ptr = INTEGER(transposed_neighbor_indices.data());
  const std::size_t requested_thread_count =
      static_cast<std::size_t>(requested_threads);
  const std::vector<pforr::IndexRange> obs_ranges = pforr::split_input_range(
      pforr::IndexRange(0, n_obs), requested_thread_count, 1);
  const std::size_t effective_threads = obs_ranges.size();

  std::vector<ParallelWorkerDiagnostics> worker_diagnostics(
      checked_vector_size<ParallelWorkerDiagnostics>(
          effective_threads, "parallel LTSA worker diagnostics"));
  SparseComponents components =
      finalize_triangular_columns(assemble_triangular_columns(
          x, value_ptr, n_neighbors, ndim, worker_diagnostics));
  const auto diagnostics = combine_worker_diagnostics(worker_diagnostics, ndim);

  // Convert through const references before named_arg's by-value assignment so
  // the R payloads do not overlap temporary copies of the C++ vectors.
  cpp11::sexp r_i(cpp11::as_sexp(components.i));
  cpp11::sexp r_p(cpp11::as_sexp(components.p));
  cpp11::sexp r_x(cpp11::as_sexp(components.x));

  return cpp11::writable::list(
      {cpp11::named_arg("i") = r_i, cpp11::named_arg("p") = r_p,
       cpp11::named_arg("x") = r_x,
       cpp11::named_arg("rank_deficient_count") =
           diagnostics.rank_deficient_count,
       cpp11::named_arg("min_local_rank") = diagnostics.min_local_rank,
       cpp11::named_arg("assembly_route") = "parallel_triangular_two_pass",
       cpp11::named_arg("requested_assembly_threads") = requested_threads,
       cpp11::named_arg("effective_assembly_threads") =
           static_cast<int>(effective_threads)});
}
