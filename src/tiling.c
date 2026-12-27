#include "tiling.h"
#include <math.h>
#include <stdlib.h>

static int in_octagonal_window(double px, double py, double r) {
    double ax = fabs(px);
    double ay = fabs(py);
    double d = (ax + ay) / sqrt(2.0);
    return (ax <= r && ay <= r && d <= r);
}

void generate_ammann_beenker(Tiling *t, int range, double window_radius) {
    double s = 1.0 / sqrt(2.0);
    t->num_nodes = 0;
    t->num_edges = 0;
    t->x_min = 1e9;
    t->x_max = -1e9;
    t->y_min = 1e9;
    t->y_max = -1e9;

    for (int n0 = -range; n0 <= range; n0++) {
        for (int n1 = -range; n1 <= range; n1++) {
            for (int n2 = -range; n2 <= range; n2++) {
                for (int n3 = -range; n3 <= range; n3++) {
                    double perp_x = n0 + s * n1 - s * n3;
                    double perp_y = -s * n1 + n2 + s * n3;
                    if (in_octagonal_window(perp_x, perp_y, window_radius)) {
                        if (t->num_nodes >= MAX_NODES) {
                            goto edges_step;
                        }
                        double par_x = n0 + s * n1 + s * n3;
                        double par_y = s * n1 + n2 - s * n3;
                        Node *nd = &t->nodes[t->num_nodes++];
                        nd->x = par_x;
                        nd->y = par_y;
                        nd->h[0] = n0;
                        nd->h[1] = n1;
                        nd->h[2] = n2;
                        nd->h[3] = n3;
                        nd->is_boundary = 0;
                        if (par_x < t->x_min) t->x_min = par_x;
                        if (par_x > t->x_max) t->x_max = par_x;
                        if (par_y < t->y_min) t->y_min = par_y;
                        if (par_y > t->y_max) t->y_max = par_y;
                    }
                }
            }
        }
    }

edges_step:
    for (int i = 0; i < t->num_nodes; i++) {
        for (int j = i + 1; j < t->num_nodes; j++) {
            double dx = t->nodes[i].x - t->nodes[j].x;
            double dy = t->nodes[i].y - t->nodes[j].y;
            double dist = sqrt(dx * dx + dy * dy);
            if (fabs(dist - 1.0) < 0.08 && t->num_edges < MAX_EDGES) {
                Edge *e = &t->edges[t->num_edges++];
                e->u = i;
                e->v = j;
                e->rest_len = dist;
                e->is_phason_edge = 0;
            }
        }
    }

    double margin = 0.25;
    for (int i = 0; i < t->num_nodes; i++) {
        double x = t->nodes[i].x;
        double y = t->nodes[i].y;
        if (x < t->x_min + margin || x > t->x_max - margin ||
            y < t->y_min + margin || y > t->y_max - margin) {
            t->nodes[i].is_boundary = 1;
        }
    }
}

int apply_phason_flip(Tiling *t, int target_node, double shift_mag) {
    if (target_node < 0 || target_node >= t->num_nodes) {
        return 0;
    }
    Node *nd = &t->nodes[target_node];
    double s = 1.0 / sqrt(2.0);
    nd->x += shift_mag * s;
    nd->y -= shift_mag * s;
    for (int i = 0; i < t->num_edges; i++) {
        if (t->edges[i].u == target_node || t->edges[i].v == target_node) {
            int other = (t->edges[i].u == target_node) ? t->edges[i].v : t->edges[i].u;
            double dx = nd->x - t->nodes[other].x;
            double dy = nd->y - t->nodes[other].y;
            t->edges[i].rest_len = sqrt(dx * dx + dy * dy);
            t->edges[i].is_phason_edge = 1;
        }
    }
    return 1;
}

int find_extreme_node(const Tiling *t, int find_rightmost) {
    int best = 0;
    for (int i = 1; i < t->num_nodes; i++) {
        if (find_rightmost) {
            if (t->nodes[i].x > t->nodes[best].x) best = i;
        } else {
            if (t->nodes[i].x < t->nodes[best].x) best = i;
        }
    }
    return best;
}