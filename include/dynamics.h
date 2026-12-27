#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "types.h"

void assemble_stiffness_matrix(const Tiling *t, const SimParams *p, double *K);
double measure_transmission(const Tiling *t, const SimParams *p, const double *K, int src_node, int dst_node);

#endif