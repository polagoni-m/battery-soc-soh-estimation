/* BMS logic: contactor/precharge state machine, debounced latched faults, current derating
 * and passive balancing (portable C99, fixed-size, no dynamic memory).
 * Mirrors batt/bms.py; current > 0 = discharge.
 */
#ifndef BMS_H
#define BMS_H

#include <stdbool.h>
#include <stdint.h>

#define BMS_MAX_CELLS 16

enum { BMS_STANDBY = 0, BMS_PRECHARGE = 1, BMS_RUN = 2, BMS_FAULT = 3 };
enum {
    BMS_F_OV = 1, BMS_F_UV = 2, BMS_F_OT = 4, BMS_F_OC_DIS = 8, BMS_F_OC_CHG = 16,
    BMS_F_PRECHARGE = 32, BMS_F_UT_CHG = 64
};

typedef struct {
    double dt, v_ov, v_uv, t_ot, t_ut_chg, i_oc_dis, i_oc_chg;
    int n_ov, n_uv, n_ot, n_oc, n_ut;
    double precharge_ratio, precharge_timeout;
    double i_max_dis, i_max_chg, t_derate_start, t_derate_end, t_chg_zero, t_chg_full;
    double v_dis_derate_start, v_dis_derate_end, v_chg_derate_start, v_chg_derate_end;
    double bal_v_min, bal_on_mv, bal_off_mv, bal_i_max;
} bms_config_t;

typedef struct {
    double v_cell[BMS_MAX_CELLS];
    double t_cell[BMS_MAX_CELLS];
    double current;
    double v_bus;
    bool enable;
    bool fault_reset;
} bms_inputs_t;

typedef struct {
    int state;
    uint32_t faults;
    bool contactor_neg, contactor_pos, precharge_relay;
    double i_lim_dis, i_lim_chg;
    bool balance[BMS_MAX_CELLS];
} bms_outputs_t;

typedef struct {
    bms_config_t cfg;
    int n_cells;
    int state;
    uint32_t faults;
    int cnt[7];            /* debounce counters, index = bit position */
    double pre_timer;
    bool bal[BMS_MAX_CELLS];
} bms_t;

void bms_default_config(bms_config_t *c);
int bms_init(bms_t *b, const bms_config_t *cfg, int n_cells);   /* 0 = ok, -1 = bad n_cells */
void bms_step(bms_t *b, const bms_inputs_t *u, bms_outputs_t *y);

#endif
