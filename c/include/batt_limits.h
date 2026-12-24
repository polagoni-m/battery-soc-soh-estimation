/* Predictive current and power limits over a horizon, by bisection on the coupled cell model
 * (portable C99, no dynamic memory, bounded work: at most n_bisect + 2 predictions of
 * horizon / dt steps). Mirrors batt/limits.py (Limiter.limit).
 */
#ifndef BATT_LIMITS_H
#define BATT_LIMITS_H

#include <stdbool.h>

#include "batt_thermal.h"

enum { LIM_NONE = 0, LIM_VOLTAGE = 1, LIM_SOC = 2, LIM_TEMPERATURE = 3, LIM_RATING = 4, LIM_CHARGE_RATE = 5 };

typedef struct {
    double v_min, v_max, soc_min, soc_max, t_max, t_margin;
    double i_max_dis, i_max_chg, t_derate_start, t_chg_zero, t_chg_full;
    double dt;                  /* prediction step [s] */
    int n_bisect;
    const double *chg_c_rate;   /* charge-rate curve on a uniform 0..1 SOC grid; NULL = none */
    int n_chg;
} limit_config_t;

typedef struct {
    double current;     /* magnitude [A] */
    double power;       /* current x lowest predicted voltage [W] */
    int binding;        /* LIM_* */
} limit_t;

void limit_default_config(limit_config_t *c);
/* x: present state (soc, v1, v2, temp) with its cell parameters. */
limit_t limit_current(const limit_config_t *c, const cell_sim_t *x, double t_amb, double horizon, bool charge);

#endif
