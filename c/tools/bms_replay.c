/* Replay results/bms/b2b/bms_vectors_py.csv inputs through the C BMS (default config,
 * 6 cells, fresh state whenever the scenario name changes).
 * usage: bms_replay in.csv out.csv */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bms.h"

#define NC 6

int main(int argc, char **argv)
{
    if (argc != 3) { fprintf(stderr, "usage: %s in.csv out.csv\n", argv[0]); return 2; }
    FILE *fi = fopen(argv[1], "r");
    FILE *fo = fopen(argv[2], "w");
    if (!fi || !fo) { perror("open"); return 1; }
    char line[4096], prev[64] = "";
    if (!fgets(line, sizeof line, fi)) { return 1; }           /* header */
    fprintf(fo, "scenario,k,state,faults,c_neg,c_pos,pre,lim_dis,lim_chg");
    for (int j = 0; j < NC; j++) { fprintf(fo, ",bal%d", j); }
    fprintf(fo, "\n");
    bms_config_t cfg;
    bms_default_config(&cfg);
    bms_t b;
    int rows = 0;
    while (fgets(line, sizeof line, fi)) {
        char *tok = strtok(line, ",");
        char name[64];
        strncpy(name, tok, sizeof name - 1);
        name[sizeof name - 1] = '\0';
        if (strcmp(name, prev) != 0) { bms_init(&b, &cfg, NC); strcpy(prev, name); }
        long k = strtol(strtok(NULL, ","), NULL, 10);
        bms_inputs_t u;
        for (int j = 0; j < NC; j++) { u.v_cell[j] = strtod(strtok(NULL, ","), NULL); }
        for (int j = 0; j < NC; j++) { u.t_cell[j] = strtod(strtok(NULL, ","), NULL); }
        u.current = strtod(strtok(NULL, ","), NULL);
        u.v_bus = strtod(strtok(NULL, ","), NULL);
        u.enable = strtol(strtok(NULL, ","), NULL, 10) != 0;
        u.fault_reset = strtol(strtok(NULL, ","), NULL, 10) != 0;
        bms_outputs_t y;
        bms_step(&b, &u, &y);
        fprintf(fo, "%s,%ld,%d,%u,%d,%d,%d,%.17g,%.17g", name, k, y.state, (unsigned)y.faults,
                y.contactor_neg, y.contactor_pos, y.precharge_relay, y.i_lim_dis, y.i_lim_chg);
        for (int j = 0; j < NC; j++) { fprintf(fo, ",%d", y.balance[j]); }
        fprintf(fo, "\n");
        rows++;
    }
    fclose(fi);
    fclose(fo);
    fprintf(stderr, "rows=%d\n", rows);
    return 0;
}
