#include "gram_cache.h"
#include "symv.h"

using namespace arma;

mat GramCache::gram(const std::vector<uword> &wanted) const {
  uword k = wanted.size();
  std::vector<uword> slots(k);
  for (uword j = 0; j < k; j++) {
    slots[j] = slot[wanted[j]];
  }
  mat out(k, k);
  for (uword j = 0; j < k; j++) {
    const double *from = G.colptr(slots[j]);
    double *to = out.colptr(j);
    for (uword i = 0; i < k; i++) {
      to[i] = from[slots[i]];
    }
  }
  return out;
}

vec GramCache::times(const std::vector<uword> &wanted, const vec &v) const {
  vec all = zeros(cols.size());
  for (uword j = 0; j < wanted.size(); j++) {
    all[slot[wanted[j]]] = v[j];
  }
  vec product(cols.size());
  symv_lower(cols.size(), G.memptr(), G.n_rows, all.memptr(), product.memptr());
  vec out(wanted.size());
  for (uword j = 0; j < wanted.size(); j++) {
    out[j] = product[slot[wanted[j]]];
  }
  return out;
}
