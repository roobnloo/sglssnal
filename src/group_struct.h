#ifndef GROUP_STRUCT_H
#define GROUP_STRUCT_H
#include <RcppArmadillo.h>

using namespace arma;

// Group k holds the coordinates elem_ids[ind(0, k)], ..., elem_ids[ind(1, k)]
// and has weight ind(2, k).
struct GroupStruct {
  uvec elem_ids;
  mat ind;
  uword num_group;

  explicit GroupStruct(const Rcpp::List &gs_list)
      : elem_ids(Rcpp::as<uvec>(gs_list["G"])),
        ind(Rcpp::as<mat>(gs_list["ind"])), num_group(ind.n_cols) {}

  uword start(uword k) const { return ind(0, k); }
  uword end(uword k) const { return ind(1, k) + 1; }
  double weight(uword k) const { return ind(2, k); }

  // Norm of the part of x in group k.
  double norm_of(const vec &x, uword k) const {
    double total = 0;
    for (uword e = start(k); e < end(k); e++) {
      total += x[elem_ids[e]] * x[elem_ids[e]];
    }
    return std::sqrt(total);
  }
};

#endif