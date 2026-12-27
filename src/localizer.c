#include "localizer.h"
#include <math.h>
#include <stdlib.h>

static void jacobi_eigenvalues(int n, double *A, double *eigvals, int max_iter) {
    for (int iter = 0; iter < max_iter; iter++) {
        int p = 0, q = 1;
        double max_off = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double val = fabs(A[i * n + j]);
                if (val > max_off) {
                    max_off = val;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-8) break;
        double app = A[p * n + p];
        double aqq = A[q * n + q];
        double apq = A[p * n + q];
        double phi = 0.5 * atan2(2.0 * apq, aqq - app);
        double c = cos(phi);
        double s = sin(phi);
        for (int i = 0; i < n; i++) {
            if (i != p && i != q) {
                double aip = A[i * n + p];
                double aiq = A[i * n + q];
                A[i * n + p] = c * aip - s * aiq;
                A[p * n + i] = A[i * n + p];
                A[i * n + q] = s * aip + c * aiq;
                A[q * n + i] = A[i * n + q];
            }
        }
        A[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p * n + q] = 0.0;
        A[q * n + p] = 0.0;
    }
    for (int i = 0; i < n; i++) {
        eigvals[i] = A[i * n + i];
    }
}

int compute_localizer_signature(const Tiling *t, const double *K,
                                double x0, double y0, double omega,
                                double kappa, double *out_gap) {
    int n_nodes = t->num_nodes;
    int m = 2 * n_nodes;
    double *L = (double *)calloc((size_t)m * (size_t)m, sizeof(double));
    double *eig = (double *)malloc((size_t)m * sizeof(double));

    double w2 = omega * omega;
    for (int i = 0; i < n_nodes; i++) {
        for (int j = 0; j < n_nodes; j++) {
            double h_sym = 0.5 * (K[(i * 3) * (n_nodes * 3) + (j * 3)] +
                                  K[(j * 3) * (n_nodes * 3) + (i * 3)]);
            if (i == j) h_sym -= w2;
            L[i * m + j] = h_sym;
            L[(i + n_nodes) * m + (j + n_nodes)] = -h_sym;
        }
        double rx = kappa * (t->nodes[i].x - x0);
        double ry = kappa * (t->nodes[i].y - y0);
        double odd_c = 0.5 * (K[(i * 3) * (n_nodes * 3) + (i * 3 + 1)] -
                              K[(i * 3 + 1) * (n_nodes * 3) + (i * 3)]);
        double coupling = rx + ry + odd_c;
        L[i * m + (i + n_nodes)] = coupling;
        L[(i + n_nodes) * m + i] = coupling;
    }

    jacobi_eigenvalues(m, L, eig, 800);

    int pos = 0, neg = 0;
    double min_abs = 1e9;
    for (int i = 0; i < m; i++) {
        if (eig[i] > 0.0) pos++;
        else if (eig[i] < 0.0) neg++;
        double av = fabs(eig[i]);
        if (av < min_abs) min_abs = av;
    }
    if (out_gap) *out_gap = min_abs;

    free(L);
    free(eig);
    return pos - neg;
}