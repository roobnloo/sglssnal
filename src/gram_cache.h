#ifndef GRAM_CACHE_H
#define GRAM_CACHE_H
#include <RcppArmadillo.h>
#include <vector>

// Inner products A_C^T A_C for a set C of columns of A, kept from one Newton
// step to the next, and from one lambda to the next. The active columns change
// little between steps, so nearly all of the Gram matrix a step needs is
// already here, and forming it is most of the work of a direct solve.
//
// A cache belongs to one A: column ids must keep their meaning. More columns
// may be appended to A at any time.
struct GramCache {
  std::vector<arma::uword> cols; // the members of C
  std::vector<int> slot;         // position in cols of each column of A, or -1
  arma::mat G;                   // leading block is A_C^T A_C, with room to grow

  arma::uword size() const { return cols.size(); }

  // The Gram matrix of the given columns, all of which must be in C.
  arma::mat gram(const std::vector<arma::uword> &wanted) const;
  // That matrix times v, without forming it.
  arma::vec times(const std::vector<arma::uword> &wanted,
                  const arma::vec &v) const;
};

#endif
