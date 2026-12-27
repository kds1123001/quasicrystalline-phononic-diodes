#include <stdio.h>
#include <stdlib.h>
#include "types.h"
#include "tiling.h"
#include "dynamics.h"
#include "localizer.h"

int main(void) {
    Tiling tiling;
    generate_ammann_beenker(&tiling, 2, 1.35);

    int src_a = find_extreme_node(&tiling, 0);
    int dst_b = find_extreme_node(&tiling, 1);

    SimParams params;
    params.mass = 1.0;
    params.inertia = 0.4;
    params.k_even = 1.0;
    params.k_odd = 0.35;
    params.k_rot = 0.5;
    params.damping = 0.04;
    params.dt = 0.08;
    params.steps = 300;
    params.omega = 1.4;
    params.kappa = 0.25;

    int ndof = tiling.num_nodes * DOF_PER_NODE;
    double *K = (double *)malloc((size_t)ndof * (size_t)ndof * sizeof(double));
    assemble_stiffness_matrix(&tiling, &params, K);

    printf("Ammann-Beenker Patch: %d nodes, %d edges\n", tiling.num_nodes, tiling.num_edges);
    printf("Port A node: %d (%.3f, %.3f) | Port B node: %d (%.3f, %.3f)\n",
           src_a, tiling.nodes[src_a].x, tiling.nodes[src_a].y,
           dst_b, tiling.nodes[dst_b].x, tiling.nodes[dst_b].y);

    printf("\n--- Baseline Non-Reciprocal Frequency Sweep ---\n");
    double omegas[4] = {0.8, 1.2, 1.6, 2.0};
    for (int i = 0; i < 4; i++) {
        params.omega = omegas[i];
        double tab = measure_transmission(&tiling, &params, K, src_a, dst_b);
        double tba = measure_transmission(&tiling, &params, K, dst_b, src_a);
        double ratio = (tba > 1e-12) ? (tab / tba) : 0.0;
        printf("omega=%.2f | T_AB=%.6e | T_BA=%.6e | Ratio=%.4f\n",
               params.omega, tab, tba, ratio);
    }

    int center_node = tiling.num_nodes / 2;
    apply_phason_flip(&tiling, center_node, 0.22);
    assemble_stiffness_matrix(&tiling, &params, K);

    printf("\n--- Post-Phason Flip (Node %d) Frequency Sweep ---\n", center_node);
    for (int i = 0; i < 4; i++) {
        params.omega = omegas[i];
        double tab = measure_transmission(&tiling, &params, K, src_a, dst_b);
        double tba = measure_transmission(&tiling, &params, K, dst_b, src_a);
        double ratio = (tba > 1e-12) ? (tab / tba) : 0.0;
        printf("omega=%.2f | T_AB=%.6e | T_BA=%.6e | Ratio=%.4f\n",
               params.omega, tab, tba, ratio);
    }

    printf("\n--- Spectral Localizer Signature Map (omega=1.40) ---\n");
    double gap = 0.0;
    double cx = 0.5 * (tiling.x_min + tiling.x_max);
    double cy = 0.5 * (tiling.y_min + tiling.y_max);
    int sig_center = compute_localizer_signature(&tiling, K, cx, cy, 1.40, params.kappa, &gap);
    printf("Bulk Center (%.2f, %.2f) | Sig=%d | Localizer Gap=%.6f\n", cx, cy, sig_center, gap);

    int sig_edge = compute_localizer_signature(&tiling, K, tiling.nodes[src_a].x, tiling.nodes[src_a].y, 1.40, params.kappa, &gap);
    printf("Edge Port A (%.2f, %.2f) | Sig=%d | Localizer Gap=%.6f\n",
           tiling.nodes[src_a].x, tiling.nodes[src_a].y, sig_edge, gap);

    free(K);
    return 0;
}