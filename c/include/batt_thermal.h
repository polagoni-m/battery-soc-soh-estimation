/* Coupled electro-thermal cell: 2RC equivalent circuit + one-state lumped thermal model
 * (portable C99, no dynamic memory). Temperature sets R0, R_j, tau_j and OCV; the circuit's
 * dissipation heats the cell. Mirrors batt/thermal.py (CoupledCell, OneState, step_heat).
 * current > 0 = discharge. Thermal parameters: thermal_params.h (generated).
 */
#ifndef BATT_THERMAL_H
#define BATT_THERMAL_H

typedef struct {
    double q_ah;        /* capacity [Ah] */
    double r_scale;     /* resistance multiplier (1 = fresh cell) */
    double c_th, r_th;  /* effective heat capacity [J/K], cell-to-ambient resistance [K/W] */
} cell_config_t;

typedef struct {
    cell_config_t cfg;
    double soc, v1, v2, temp;   /* state; temp in degC */
    double heat;                /* mean dissipation of the last step [W] */
} cell_sim_t;

void cell_default_config(cell_config_t *c, double q_ah);        /* fitted thermal parameters */
void cell_init(cell_sim_t *s, const cell_config_t *cfg, double soc0, double temp0);
/* Terminal voltage at the present state for current i. */
double cell_terminal(const cell_sim_t *s, double i);
/* Advance by dt seconds with current i and ambient temperature t_amb held constant. */
void cell_step(cell_sim_t *s, double i, double t_amb, double dt);

/* Exact mean dissipation of R0 and two RC branches over one zero-order-hold step.
 * v = RC voltages at the start of the step, a[j] = exp(-dt / tau[j]). */
double cell_step_heat(double i, double r0, const double r[2], const double tau[2],
                      const double a[2], const double v[2], double dt);

#endif
