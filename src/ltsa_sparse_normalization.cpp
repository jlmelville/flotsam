#include "ltsa_internal.h"

// ps partitions CSC values xs by column; multiply each column's stored values
// by its corresponding scale in ds.
[[cpp11::register]] cpp11::doubles scale_csc_columns(const cpp11::integers &ps,
                                                     const cpp11::doubles &xs,
                                                     const cpp11::doubles &ds) {
  cpp11::writable::doubles dxs(xs.size());

  for (R_xlen_t i = 0; i < ds.size(); i++) {
    R_xlen_t begin = ps[i];
    R_xlen_t end = ps[i + 1];
    for (R_xlen_t j = begin; j < end; j++) {
      dxs[j] = xs[j] * ds[i];
    }
  }

  return dxs;
}
