/* C unit tests for the coupled cell and the limiter (no framework). */
#include <math.h>
#include <stddef.h>
#include <stdio.h>

#include "batt_ekf.h"
#include "batt_limits.h"

static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)

int main(void)
{
    cell_config_t cc;
    cell_sim_t s;
    cell_default_config(&cc, 2.78);

    /* rest: nothing changes, voltage = OCV; warm cell relaxes to ambient exactly */
    cell_init(&s, &cc, 0.6, 25.0);
    double ocv, sl;
    cell_ocv_and_slope(0.6, 25.0, &ocv, &sl);
    for (int k = 0; k < 100; k++) { cell_step(&s, 0.0, 25.0, 1.0); }
    CHECK(s.soc == 0.6 && s.temp == 25.0 && s.heat == 0.0 && cell_terminal(&s, 0.0) == ocv);
    cell_init(&s, &cc, 0.6, 35.0);
    for (int k = 0; k < 100; k++) { cell_step(&s, 0.0, 25.0, 1.0); }
    CHECK(fabs(s.temp - (25.0 + 10.0 * exp(-100.0 / (cc.c_th * cc.r_th)))) < 1e-9);

    /* energy balance of one RC pair of branches: dissipation = supplied - stored */
    double r[2] = {0.015, 0.02}, tau[2] = {5.0, 80.0}, a[2], v[2] = {0.03, -0.01}, i = 7.0, dt = 1.0;
    double supplied = 0.03 * i * i * dt, stored = 0.0;
    for (int j = 0; j < 2; j++) {
        a[j] = exp(-dt / tau[j]);
        double e = v[j] - r[j] * i, v1 = r[j] * i + e * a[j];
        supplied += i * (r[j] * i * dt + e * tau[j] * (1.0 - a[j]));
        stored += 0.5 * tau[j] / r[j] * (v1 * v1 - v[j] * v[j]);
    }
    CHECK(fabs(cell_step_heat(i, 0.03, r, tau, a, v, dt) * dt - (supplied - stored)) < 1e-12);

    /* limits: the returned current holds, 1 % more does not; orderings and zero cases */
    limit_config_t lc;
    limit_default_config(&lc);
    cell_init(&s, &cc, 0.10, 10.0);
    limit_t y2 = limit_current(&lc, &s, 10.0, 2.0, false), y30 = limit_current(&lc, &s, 10.0, 30.0, false);
    CHECK(y2.current > y30.current && y30.current > 0.0 && y30.binding == LIM_VOLTAGE);
    for (int trial = 0; trial < 2; trial++) {
        cell_sim_t x = s;
        double cur = y30.current * (trial ? 1.01 : 1.0), lo = 1e9;
        for (int k = 0; k <= 30; k++) {
            double vt = cell_terminal(&x, cur);
            if (vt < lo) { lo = vt; }
            if (k < 30) { cell_step(&x, cur, 10.0, 1.0); }
        }
        CHECK(trial ? lo < lc.v_min : lo >= lc.v_min);
    }
    cell_init(&s, &cc, 0.6, 25.0);
    CHECK(limit_current(&lc, &s, 25.0, 10.0, true).binding == LIM_CHARGE_RATE);
    lc.chg_c_rate = NULL;
    CHECK(limit_current(&lc, &s, 25.0, 10.0, true).binding == LIM_RATING);
    /* charging an aged cell below the discharge SOC floor (5 %), and discharging near full SOC */
    limit_default_config(&lc);
    cc.q_ah = 0.7 * 2.78;
    cc.r_scale = 2.1;
    for (int k = 0; k <= 5; k++) {
        cell_init(&s, &cc, 0.01 * k, 25.0);
        limit_t y = limit_current(&lc, &s, 25.0, 30.0, true);
        CHECK(y.current > 4.0 && y.binding != LIM_SOC);
        cell_init(&s, &cc, 1.0 - 0.002 * k, 25.0);
        CHECK(limit_current(&lc, &s, 25.0, 30.0, false).current > 5.0);
    }
    /* 300 s hold: ends at t_max minus the 0.9 degC margin */
    cell_default_config(&cc, 2.78);
    cell_init(&s, &cc, 0.8, 45.0);
    limit_t yt = limit_current(&lc, &s, 45.0, 300.0, false);
    for (int k = 0; k < 300; k++) { cell_step(&s, yt.current, 45.0, 1.0); }
    CHECK(yt.binding == LIM_TEMPERATURE && fabs(s.temp - 54.1) < 1e-3);
    cell_init(&s, &cc, 0.6, 25.0);
    lc.chg_c_rate = NULL;
    s.temp = 0.0;
    CHECK(limit_current(&lc, &s, 0.0, 10.0, true).current == 0.0);
    s.temp = 56.0;
    CHECK(limit_current(&lc, &s, 40.0, 10.0, false).current == 0.0);
    printf("%s (%d failures)\n", fails ? "FAILED" : "ALL THERMAL AND LIMIT UNIT TESTS PASSED", fails);
    return fails != 0;
}
