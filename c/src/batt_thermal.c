#include "batt_thermal.h"

#include <math.h>

#include "batt_ekf.h"
#include "thermal_params.h"

static double clamp01(double s) { return s < 0.0 ? 0.0 : (s > 1.0 ? 1.0 : s); }

void cell_default_config(cell_config_t *c, double q_ah)
{
    c->q_ah = q_ah;
    c->r_scale = 1.0;
    c->c_th = TH_C_J_PER_K;
    c->r_th = TH_R_K_PER_W;
}

void cell_init(cell_sim_t *s, const cell_config_t *cfg, double soc0, double temp0)
{
    s->cfg = *cfg;
    s->soc = soc0;
    s->v1 = 0.0;
    s->v2 = 0.0;
    s->temp = temp0;
    s->heat = 0.0;
}

double cell_terminal(const cell_sim_t *s, double i)
{
    double r0, r[2], tau[2], ocv, slope;
    double sc = clamp01(s->soc);
    cell_params(sc, s->temp, &r0, r, tau);
    cell_ocv_and_slope(sc, s->temp, &ocv, &slope);
    return ocv - s->cfg.r_scale * r0 * i - (s->v1 + s->v2);
}

double cell_step_heat(double i, double r0, const double r[2], const double tau[2],
                      const double a[2], const double v[2], double dt)
{
    double q = i * i * r0;
    for (int j = 0; j < 2; j++) {
        double e = v[j] - r[j] * i;
        q += (r[j] * i * i + 2.0 * i * e * tau[j] * (1.0 - a[j]) / dt
              + e * e * tau[j] * (1.0 - a[j] * a[j]) / (2.0 * dt * r[j]));
    }
    return q;
}

void cell_step(cell_sim_t *s, double i, double t_amb, double dt)
{
    double r0, r[2], tau[2], a[2];
    double v[2] = {s->v1, s->v2};
    cell_params(clamp01(s->soc), s->temp, &r0, r, tau);
    r0 *= s->cfg.r_scale;
    for (int j = 0; j < 2; j++) {
        r[j] = s->cfg.r_scale * r[j];
        a[j] = exp(-dt / tau[j]);
    }
    s->heat = cell_step_heat(i, r0, r, tau, a, v, dt);
    s->v1 = a[0] * v[0] + r[0] * (1.0 - a[0]) * i;
    s->v2 = a[1] * v[1] + r[1] * (1.0 - a[1]) * i;
    s->soc -= dt * i / (3600.0 * s->cfg.q_ah);
    double at = exp(-dt / (s->cfg.r_th * s->cfg.c_th));
    s->temp = t_amb + at * (s->temp - t_amb) + s->cfg.r_th * (1.0 - at) * s->heat;
}
