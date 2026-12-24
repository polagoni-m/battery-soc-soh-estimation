#include "batt_limits.h"

#include <stddef.h>

#include "thermal_params.h"

void limit_default_config(limit_config_t *c)
{
    c->v_min = 2.80; c->v_max = 4.20; c->soc_min = 0.05; c->soc_max = 1.00;
    c->t_max = 55.0; c->t_margin = LIMIT_T_MARGIN_C;
    c->i_max_dis = 20.0; c->i_max_chg = 6.0; c->t_derate_start = 50.0;
    c->t_chg_zero = 0.0; c->t_chg_full = 10.0;
    c->dt = 1.0; c->n_bisect = 24;
    c->chg_c_rate = CHG_C_RATE; c->n_chg = CHG_N;
}

static double ramp(double x, double full, double zero)
{
    double f = (x - zero) / (full - zero);
    return f < 0.0 ? 0.0 : (f > 1.0 ? 1.0 : f);
}

static double rating(const limit_config_t *c, double temp, bool charge)
{
    double f = ramp(temp, c->t_derate_start, c->t_max);
    if (charge) { return c->i_max_chg * f * ramp(temp, c->t_chg_full, c->t_chg_zero); }
    return c->i_max_dis * f;
}

static double charge_rate_cap(const double *curve, int n, double soc)
{
    double s = (soc < 0.0 ? 0.0 : (soc > 1.0 ? 1.0 : soc)) * (n - 1);
    int k = (int)s;
    if (k > n - 2) { k = n - 2; }
    return curve[k] + (s - k) * (curve[k + 1] - curve[k]);
}

/* Hold current i over n steps; returns the violated constraint and the lowest voltage. chg selects
 * the set of limits: the sign of i cannot tell the direction of a zero-current request. */
static int predict(const limit_config_t *c, cell_sim_t s, double t_amb, double i, bool chg, int n, double *lowest)
{
    double lo = 1e9;
    int why = LIM_NONE;
    for (int k = 0; k <= n; k++) {
        double v = cell_terminal(&s, i);
        if (v < lo) { lo = v; }
        if (chg ? (v > c->v_max) : (v < c->v_min)) { why = LIM_VOLTAGE; break; }
        if (chg ? (s.soc > c->soc_max) : (s.soc < c->soc_min)) { why = LIM_SOC; break; }
        if (s.temp > c->t_max - c->t_margin) { why = LIM_TEMPERATURE; break; }
        if (chg && c->chg_c_rate != NULL && -i > s.cfg.q_ah * charge_rate_cap(c->chg_c_rate, c->n_chg, s.soc)) {
            why = LIM_CHARGE_RATE;
            break;
        }
        if (k < n) { cell_step(&s, i, t_amb, c->dt); }
    }
    *lowest = lo;
    return why;
}

limit_t limit_current(const limit_config_t *c, const cell_sim_t *x, double t_amb, double horizon, bool charge)
{
    limit_t y;
    double sg = charge ? -1.0 : 1.0;
    int n = (int)(horizon / c->dt + 0.5);
    double cap = rating(c, x->temp, charge), v;
    int why = predict(c, *x, t_amb, sg * cap, charge, n, &v);
    if (why == LIM_NONE) {
        y.current = cap; y.power = cap * v; y.binding = LIM_RATING;
        return y;
    }
    double good = 0.0, bad = cap, v_good;
    int w = predict(c, *x, t_amb, 0.0, charge, n, &v_good);
    if (w != LIM_NONE) {
        y.current = 0.0; y.power = 0.0; y.binding = w;
        return y;
    }
    for (int k = 0; k < c->n_bisect; k++) {
        double mid = 0.5 * (good + bad);
        w = predict(c, *x, t_amb, sg * mid, charge, n, &v);
        if (w == LIM_NONE) { good = mid; v_good = v; } else { bad = mid; why = w; }
    }
    y.current = good; y.power = good * v_good; y.binding = why;
    return y;
}
