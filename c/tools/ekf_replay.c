/* Replay a CSV of (current_A_discharge_pos, voltage_V, temp_C) rows through the C EKF.
 * usage: ekf_replay in.csv out.csv q_ah sigma_v sigma_i sigma_vrc soc0 p0_soc dt
 * Writes soc,v1,v2 per row (%.17g) and prints the mean time per step to stderr. */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "batt_ekf.h"

#define MAX_ROWS 400000
static double I[MAX_ROWS], V[MAX_ROWS], T[MAX_ROWS], OUT[MAX_ROWS][3];

int main(int argc, char **argv)
{
    if (argc != 10) {
        fprintf(stderr, "usage: %s in.csv out.csv q_ah sigma_v sigma_i sigma_vrc soc0 p0_soc dt\n", argv[0]);
        return 2;
    }
    FILE *fi = fopen(argv[1], "r");
    if (!fi) { perror("in"); return 1; }
    int n = 0;
    while (n < MAX_ROWS && fscanf(fi, "%lf,%lf,%lf", &I[n], &V[n], &T[n]) == 3) { n++; }
    fclose(fi);
    ekf_config_t cfg = {atof(argv[3]), atof(argv[4]), atof(argv[5]), atof(argv[6])};
    double dt = atof(argv[9]);
    ekf_t f;
    ekf_init(&f, &cfg, atof(argv[7]), atof(argv[8]));
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    for (int k = 0; k < n; k++) {
        ekf_step(&f, I[k], V[k], T[k], dt);
        OUT[k][0] = f.x[0]; OUT[k][1] = f.x[1]; OUT[k][2] = f.x[2];
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double ns = (t1.tv_sec - t0.tv_sec) * 1e9 + (t1.tv_nsec - t0.tv_nsec);
    FILE *fo = fopen(argv[2], "w");
    if (!fo) { perror("out"); return 1; }
    for (int k = 0; k < n; k++) { fprintf(fo, "%.17g,%.17g,%.17g\n", OUT[k][0], OUT[k][1], OUT[k][2]); }
    fclose(fo);
    fprintf(stderr, "rows=%d ns_per_step=%.1f\n", n, n ? ns / n : 0.0);
    return 0;
}
