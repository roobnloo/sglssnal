#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include "symv.h"
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif

void symv_lower(int n, const double *V, int stride, const double *x,
                double *out) {
  int one = 1;
  double alpha = 1, beta = 0;
  F77_CALL(dsymv)
  ("L", &n, &alpha, V, &stride, x, &one, &beta, out, &one FCONE);
}
