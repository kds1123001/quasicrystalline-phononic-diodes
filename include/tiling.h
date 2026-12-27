#ifndef TILING_H
#define TILING_H

#include "types.h"

void generate_ammann_beenker(Tiling *t, int range, double window_radius);
int apply_phason_flip(Tiling *t, int target_node, double shift_mag);
int find_extreme_node(const Tiling *t, int find_rightmost);

#endif