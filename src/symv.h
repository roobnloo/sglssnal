#ifndef SYMV_H
#define SYMV_H

// out = V * x for a symmetric n x n V with the given column stride, of which
// only the lower triangle is read. Armadillo has no product that makes use of
// the symmetry, which halves the memory to be read, and that is what takes the
// time for a large V. It lives in its own file because BLAS.h and Armadillo
// declare some of the same functions in conflicting ways.
void symv_lower(int n, const double *V, int stride, const double *x,
                double *out);

#endif
