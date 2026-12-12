#include "ltsa_internal.h"

// ps partitions CSC values xs by column; multiply each column's stored values
// by its corresponding scale in ds.
[[cpp11::register]] cpp11::doubles scale_csc_columns(const cpp11::integers &ps,
                                                     const cpp11::doubles &xs,
                                                     const cpp11::doubles &ds) {
  auto nrow = ds.size();
  if (nrow != ps.size() - 1) {
    cpp11::stop("Inconsistent diagonal and pointer lengths");
  }
  if (xs.size() != ps[nrow]) {
    cpp11::stop("Inconsistent value and pointers");
  }
  if (ps[0] != 0) {
    cpp11::stop("CSC column pointers must start at zero");
  }
  cpp11::writable::doubles dxs(xs.size());

  for (R_xlen_t i = 0; i < nrow; i++) {
    R_xlen_t begin = ps[i];
    R_xlen_t end = ps[i + 1];
    if (end < begin || end > xs.size()) {
      cpp11::stop("Invalid CSC column pointers");
    }
    for (R_xlen_t j = begin; j < end; j++) {
      dxs[j] = xs[j] * ds[i];
    }
  }

  return dxs;
}
