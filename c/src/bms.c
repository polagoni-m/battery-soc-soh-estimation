#include "bms.h"

void bms_default_config(bms_config_t *c)
{
    c->dt = 0.1; c->v_ov = 4.25; c->v_uv = 2.50; c->t_ot = 60.0; c->t_ut_chg = -5.0;
    c->i_oc_dis = 25.0; c->i_oc_chg = 8.0;
    c->n_ov = 5; c->n_uv = 5; c->n_ot = 10; c->n_oc = 3; c->n_ut = 10;
    c->precharge_ratio = 0.95; c->precharge_timeout = 3.0;
    c->i_max_dis = 20.0; c->i_max_chg = 6.0; c->t_derate_start = 45.0; c->t_derate_end = 60.0;
    c->t_chg_zero = 0.0; c->t_chg_full = 10.0;
    c->v_dis_derate_start = 3.20; c->v_dis_derate_end = 2.80;
    c->v_chg_derate_start = 4.10; c->v_chg_derate_end = 4.20;
    c->bal_v_min = 3.40; c->bal_on_mv = 10.0; c->bal_off_mv = 3.0; c->bal_i_max = 0.5;
}

int bms_init(bms_t *b, const bms_config_t *cfg, int n_cells)
{
    if (n_cells < 1 || n_cells > BMS_MAX_CELLS) { return -1; }
    b->cfg = *cfg;
    b->n_cells = n_cells;
    b->state = BMS_STANDBY;
    b->faults = 0;
    b->pre_timer = 0.0;
    for (int k = 0; k < 7; k++) { b->cnt[k] = 0; }
    for (int k = 0; k < BMS_MAX_CELLS; k++) { b->bal[k] = false; }
    return 0;
}

static int bitpos(uint32_t bit)
{
    int p = 0;
    while ((bit >> p) != 1u) { p++; }
    return p;
}

static void debounce(bms_t *b, uint32_t bit, bool cond, int n)
{
    int *c = &b->cnt[bitpos(bit)];
    if (cond) {
        (*c)++;
        if (*c >= n) { b->faults |= bit; }
    } else {
        *c = 0;
    }
}

static double ramp(double x, double x_full, double x_zero)
{
    double f = (x - x_zero) / (x_full - x_zero);
    return f < 0.0 ? 0.0 : (f > 1.0 ? 1.0 : f);
}

void bms_step(bms_t *b, const bms_inputs_t *u, bms_outputs_t *y)
{
    const bms_config_t *c = &b->cfg;
    double vmax = u->v_cell[0], vmin = u->v_cell[0], tmax = u->t_cell[0], tmin = u->t_cell[0];
    double v_pack = 0.0;
    for (int k = 0; k < b->n_cells; k++) {
        if (u->v_cell[k] > vmax) { vmax = u->v_cell[k]; }
        if (u->v_cell[k] < vmin) { vmin = u->v_cell[k]; }
        if (u->t_cell[k] > tmax) { tmax = u->t_cell[k]; }
        if (u->t_cell[k] < tmin) { tmin = u->t_cell[k]; }
        v_pack += u->v_cell[k];
    }
    /* fault detection (debounced, latched) */
    debounce(b, BMS_F_OV, vmax > c->v_ov, c->n_ov);
    debounce(b, BMS_F_UV, vmin < c->v_uv, c->n_uv);
    debounce(b, BMS_F_OT, tmax > c->t_ot, c->n_ot);
    debounce(b, BMS_F_OC_DIS, u->current > c->i_oc_dis, c->n_oc);
    debounce(b, BMS_F_OC_CHG, -u->current > c->i_oc_chg, c->n_oc);
    debounce(b, BMS_F_UT_CHG, (tmin < c->t_ut_chg) && (u->current < -0.5), c->n_ut);

    /* state machine */
    if (b->faults && b->state != BMS_FAULT) { b->state = BMS_FAULT; }
    switch (b->state) {
    case BMS_STANDBY:
        if (u->enable && !b->faults) { b->state = BMS_PRECHARGE; b->pre_timer = 0.0; }
        break;
    case BMS_PRECHARGE:
        b->pre_timer += c->dt;
        if (!u->enable) {
            b->state = BMS_STANDBY;
        } else if (u->v_bus >= c->precharge_ratio * v_pack) {
            b->state = BMS_RUN;
        } else if (b->pre_timer >= c->precharge_timeout) {
            b->faults |= BMS_F_PRECHARGE;
            b->state = BMS_FAULT;
        }
        break;
    case BMS_RUN:
        if (!u->enable) { b->state = BMS_STANDBY; }
        break;
    case BMS_FAULT:
    default:
        if (u->fault_reset && !u->enable) {
            static const uint32_t bits[6] = {BMS_F_OV, BMS_F_UV, BMS_F_OT, BMS_F_OC_DIS, BMS_F_OC_CHG, BMS_F_UT_CHG};
            uint32_t keep = 0;
            for (int k = 0; k < 6; k++) {
                if ((b->faults & bits[k]) && b->cnt[bitpos(bits[k])] > 0) { keep |= bits[k]; }
            }
            b->faults = keep;
            if (!b->faults) { b->state = BMS_STANDBY; }
        }
        break;
    }

    /* derating */
    double fT = ramp(tmax, c->t_derate_start, c->t_derate_end);
    double lim_dis = c->i_max_dis * fT * ramp(vmin, c->v_dis_derate_start, c->v_dis_derate_end);
    double lim_chg = c->i_max_chg * fT * ramp(tmin, c->t_chg_full, c->t_chg_zero)
                     * ramp(vmax, c->v_chg_derate_start, c->v_chg_derate_end);
    if (b->state != BMS_RUN) { lim_dis = 0.0; lim_chg = 0.0; }

    /* passive balancing */
    bool allow = (b->state != BMS_FAULT) && (vmax > c->bal_v_min) && (u->current < c->bal_i_max);
    for (int k = 0; k < b->n_cells; k++) {
        double d_mv = 1000.0 * (u->v_cell[k] - vmin);
        if (!allow) { b->bal[k] = false; }
        else if (d_mv > c->bal_on_mv) { b->bal[k] = true; }
        else if (d_mv < c->bal_off_mv) { b->bal[k] = false; }
    }

    bool closed = (b->state == BMS_PRECHARGE) || (b->state == BMS_RUN);
    y->state = b->state;
    y->faults = b->faults;
    y->contactor_neg = closed;
    y->contactor_pos = (b->state == BMS_RUN);
    y->precharge_relay = (b->state == BMS_PRECHARGE);
    y->i_lim_dis = lim_dis;
    y->i_lim_chg = lim_chg;
    for (int k = 0; k < BMS_MAX_CELLS; k++) { y->balance[k] = (k < b->n_cells) ? b->bal[k] : false; }
}
