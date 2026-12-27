#ifndef TYPES_H
#define TYPES_H

#include <stddef.h>

#define MAX_NODES 128
#define MAX_EDGES 512
#define DOF_PER_NODE 3
#define MAX_DOF (MAX_NODES * DOF_PER_NODE)
#define PI 3.14159265358979323846

typedef struct {
    double x;
    double y;
    int h[4];
    int is_boundary;
} Node;

typedef struct {
    int u;
    int v;
    double rest_len;
    int is_phason_edge;
} Edge;

typedef struct {
    Node nodes[MAX_NODES];
    Edge edges[MAX_EDGES];
    int num_nodes;
    int num_edges;
    double x_min, x_max, y_min, y_max;
} Tiling;

typedef struct {
    double re;
    double im;
} Complex;

typedef struct {
    double mass;
    double inertia;
    double k_even;
    double k_odd;
    double k_rot;
    double damping;
    double dt;
    int steps;
    double omega;
    double kappa;
} SimParams;

#endif