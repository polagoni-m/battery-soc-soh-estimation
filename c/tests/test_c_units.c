/* Minimal C unit tests (no framework): table lookups, EKF sanity, BMS debounce/precharge. */
#include <math.h>
#include <stdio.h>

#include "batt_ekf.h"
#include "bms.h"

static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)

int main(void)
{
    double o1, s1, o2, s2, r0, r[2], tau[2];
    cell_ocv_and_slope(0.2, 25.0, &o1, &s1);
    cell_ocv_and_slope(0.8, 25.0, &o2, &s2);
    CHECK(o2 > o1 && s1 > 0.0 && s2 > 0.0);
    cell_ocv_and_slope(1.02, 25.0, &o2, &s2);       /* extrapolated above 100 % */
    CHECK(o2 > 4.1);
    cell_params(0.5, 25.0, &r0, r, tau);
    CHECK(r0 > 1e-3 && r0 < 0.2 && tau[0] < tau[1]);
    cell_params(0.5, -40.0, &r0, r, tau);           /* clamped below table range */
    CHECK(isfinite(r0) && r0 > 0.0);

    /* EKF at rest from a wrong initial SOC converges to the OCV-implied SOC */
    ekf_config_t cfg = {2.78, 0.01, 0.05, 2e-4};
    ekf_t f;
    ekf_init(&f, &cfg, 0.3, 0.2);
    double v_true;
    cell_ocv_and_slope(0.7, 25.0, &v_true, &s1);
    for (int k = 0; k < 200; k++) { ekf_step(&f, 0.0, v_true, 25.0, 1.0); }
    CHECK(fabs(f.x[0] - 0.7) < 0.01);

    /* BMS: OV needs n_ov consecutive samples; precharge timeout */
    bms_config_t c;
    bms_default_config(&c);
    bms_t b;
    CHECK(bms_init(&b, &c, 0) == -1);
    CHECK(bms_init(&b, &c, 4) == 0);
    bms_inputs_t u = {{3.7, 3.7, 3.7, 3.7}, {25, 25, 25, 25}, 0.0, 0.0, false, false};
    bms_outputs_t y;
    u.v_cell[2] = 4.3;
    for (int k = 0; k < c.n_ov - 1; k++) { bms_step(&b, &u, &y); }
    CHECK(y.faults == 0);
    bms_step(&b, &u, &y);
    CHECK((y.faults & BMS_F_OV) && y.state == BMS_FAULT && !y.contactor_pos);
    bms_init(&b, &c, 4);
    u.v_cell[2] = 3.7;
    u.enable = true;
    int k = 0;
    do { bms_step(&b, &u, &y); k++; } while (y.state != BMS_FAULT && k < 100);
    CHECK(y.faults == BMS_F_PRECHARGE && k == 31);
    printf("%s (%d failures)\n", fails ? "FAILED" : "ALL C UNIT TESTS PASSED", fails);
    return fails != 0;
}
