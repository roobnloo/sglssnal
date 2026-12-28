#ifndef GROUP_STRUCT_H
#define GROUP_STRUCT_H
#include <RcppArmadillo.h>

using namespace arma;

struct GroupStruct {
  sp_mat pma;
  uvec elem_ids;
  mat ind;
  uword num_group;
};

#endif