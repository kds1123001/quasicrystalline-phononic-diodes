#include "dynamics.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

void assemble_stiffness_matrix(const Tiling *t, const SimParams *p, double *K) {
    int ndof = t->num_nodes * DOF_PER_NODE;
    memset(K, 0, (size_t)ndof * (size_t)ndof * sizeof(double));

    for (int e = 0; e < t->num_edges; e++) {
        int u = t->edges[e].u;
        int v = t->edges[e].v;
        double dx = t->nodes[v].x - t->nodes[u].x;
        double dy = t->nodes[v].y - t->nodes[u].y;
        double len = sqrt(dx * dx + dy * dy);
        if (len < 1e-9) continue;
        double c = dx / len;
        double s = dy / len;

        double k_ev = t->edges[e].is_phason_edge ? p->k_even * 0.85 : p->k_even;
        double k_od = t->edges[e].is_phason_edge ? p->k_odd * 1.45 : p->k_odd;

        double block[3][3];
        block[0][0] = k_ev * c * c;
        block[0][1] = k_ev * c * s + k_od;
        block[0][2] = -0.5 * k_od * s;
        block[1][0] = k_ev * c * s - k_od;
        block[1][1] = k_ev * s * s;
        block[1][2] = 0.5 * k_od * c;
        block[2][0] = -0.5 * k_od * s;
        block[2][1] = 0.5 * k_od * c;
        block[2][2] = p->k_rot;

        for (int r = 0; r < 3; r++) {
            for (int col = 0; col < 3; col++) {
                int ur = u * 3 + r;
                int uc = u * 3 + col;
                int vr = v * 3 + r;
                int vc = v * 3 + col;
                double val = block[r][col];
                K[ur * ndof + uc] += val;
                K[vr * ndof + vc] += val;
                K[ur * ndof + vc] -= val;
                K[vr * ndof + uc] -= val;
            }
        }
    }
}

static void compute_accel(int ndof, const double *K, const SimParams *p,
                          const double *x, const double *v,
                          int src_node, double time, double *a) {
    for (int i = 0; i < ndof; i++) {
        double m = (i % 3 == 2) ? p->inertia : p->mass;
        double fx = 0.0;
        const double *row = &K[i * ndof];
        for (int j = 0; j < ndof; j++) {
            fx -= row[j] * x[j];
        }
        double fd = -p->damping * v[i];
        double f_ext = 0.0;
        if (i == src_node * 3) {
            double env = exp(-0.04 * (time - 6.0) * (time - 6.0));
            f_ext = env * sin(p->omega * time);
        }
        a[i] = (fx + fd + f_ext) / m;
    }
}

double measure_transmission(const Tiling *t, const SimParams *p, const double *K, int src_node, int dst_node) {
    int ndof = t->num_nodes * DOF_PER_NODE;
    double *x = (double *)calloc((size_t)ndof, sizeof(double));
    double *v = (double *)calloc((size_t)ndof, sizeof(double));
    double *kx1 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kv1 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kx2 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kv2 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kx3 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kv3 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kx4 = (double *)malloc((size_t)ndof * sizeof(double));
    double *kv4 = (double *)malloc((size_t)ndof * sizeof(double));
    double *tx = (double *)malloc((size_t)ndof * sizeof(double));
    double *tv = (double *)malloc((size_t)ndof * sizeof(double));

    double dt = p->dt;
    double energy_dst = 0.0;

    for (int step = 0; step < p->steps; step++) {
        double time = step * dt;
        compute_accel(ndof, K, p, x, v, src_node, time, kv1);
        for (int i = 0; i < ndof; i++) {
            kx1[i] = v[i];
            tx[i] = x[i] + 0.5 * dt * kx1[i];
            tv[i] = v[i] + 0.5 * dt * kv1[i];
        }
        compute_accel(ndof, K, p, tx, tv, src_node, time + 0.5 * dt, kv2);
        for (int i = 0; i < ndof; i++) {
            kx2[i] = tv[i];
            tx[i] = x[i] + 0.5 * dt * kx2[i];
            tv[i] = v[i] + 0.5 * dt * kv2[i];
        }
        compute_accel(ndof, K, p, tx, tv, src_node, time + 0.5 * dt, kv3);
        for (int i = 0; i < ndof; i++) {
            kx3[i] = tv[i];
            tx[i] = x[i] + dt * kx3[i];
            tv[i] = v[i] + dt * kv3[i];
        }
        compute_accel(ndof, K, p, tx, tv, src_node, time + dt, kv4);
        for (int i = 0; i < ndof; i++) {
            kx4[i] = tv[i];
            x[i] += (dt / 6.0) * (kx1[i] + 2.0 * kx2[i] + 2.0 * kx3[i] + kx4[i]);
            v[i] += (dt / 6.0) * (kv1[i] + 2.0 * kv2[i] + 2.0 * kv3[i] + kv4[i]);
        }

        double vx = v[dst_node * 3];
        double vy = v[dst_node * 3 + 1];
        double vw = v[dst_node * 3 + 2];
        energy_dst += 0.5 * (p->mass * (vx * vx + vy * vy) + p->inertia * vw * vw) * dt;
    }

    free(x); free(v);
    free(kx1); free(kv1); free(kx2); free(kv2);
    free(kx3); free(kv3); free(kx4); free(kv4);
    free(tx); free(tv);
    return energy_dst;
}