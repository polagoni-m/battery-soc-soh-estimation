/* Replay tool for the coupled cell and the limiter (back-to-back checks against Python).
 * usage: thermal_replay plant  in.csv out.csv q_ah r_scale soc0 temp0 dt
 *            in: current_A,t_ambient ; out: voltage,soc,temp,heat per step (state before the step)
 *        thermal_replay limits in.csv out.csv
 *            in: q_ah,r_scale,soc,v1,v2,temp,t_amb,horizon,charge ; out: current,power,binding
 * Prints the mean time per row to stderr. */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "batt_limits.h"

#define MAX_ROWS 100000
static double IN[MAX_ROWS][9], OUT[MAX_ROWS][4];

static int read_rows(FILE *f, int nc)
{
    int n = 0;
    while (n < MAX_ROWS) {
        for (int j = 0; j < nc; j++) {
            if (fscanf(f, j ? ",%lf" : "%lf", &IN[n][j]) != 1) { return n; }
        }
        n++;
    }
    return n;
}

int main(int argc, char **argv)
{
    int plant = argc == 9 && strcmp(argv[1], "plant") == 0;
    int lims = argc == 4 && strcmp(argv[1], "limits") == 0;
    if (!plant && !lims) { fprintf(stderr, "usage: see the header of thermal_replay.c\n"); return 2; }
    FILE *fi = fopen(argv[2], "r");
    if (!fi) { perror("in"); return 1; }
    int n = read_rows(fi, plant ? 2 : 9), nc = plant ? 4 : 3;
    fclose(fi);
    cell_config_t cc;
    cell_sim_t s;
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    if (plant) {
        cell_default_config(&cc, atof(argv[4]));
        cc.r_scale = atof(argv[5]);
        cell_init(&s, &cc, atof(argv[6]), atof(argv[7]));
        double dt = atof(argv[8]);
        for (int k = 0; k < n; k++) {
            OUT[k][0] = cell_terminal(&s, IN[k][0]);
            OUT[k][1] = s.soc;
            OUT[k][2] = s.temp;
            cell_step(&s, IN[k][0], IN[k][1], dt);
            OUT[k][3] = s.heat;
        }
    } else {
        limit_config_t lc;
        limit_default_config(&lc);
        for (int k = 0; k < n; k++) {
            cell_default_config(&cc, IN[k][0]);
            cc.r_scale = IN[k][1];
            cell_init(&s, &cc, IN[k][2], IN[k][5]);
            s.v1 = IN[k][3];
            s.v2 = IN[k][4];
            limit_t y = limit_current(&lc, &s, IN[k][6], IN[k][7], IN[k][8] > 0.5);
            OUT[k][0] = y.current;
            OUT[k][1] = y.power;
            OUT[k][2] = y.binding;
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double ns = (t1.tv_sec - t0.tv_sec) * 1e9 + (t1.tv_nsec - t0.tv_nsec);
    FILE *fo = fopen(argv[3], "w");
    if (!fo) { perror("out"); return 1; }
    for (int k = 0; k < n; k++) {
        for (int j = 0; j < nc; j++) { fprintf(fo, j ? ",%.17g" : "%.17g", OUT[k][j]); }
        fprintf(fo, "\n");
    }
    fclose(fo);
    fprintf(stderr, "rows=%d ns_per_row=%.1f\n", n, n ? ns / n : 0.0);
    return 0;
}
