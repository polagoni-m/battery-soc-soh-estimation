/* 2RC Thevenin-model extended Kalman filter for cell SOC (portable C99, no dynamic memory).
 *
 * State x = [SOC, v1, v2]; input i [A, discharge > 0]; measurement v [V]; cell temperature T.
 * Model tables (OCV(SOC,T), R0/R1/R2/tau1/tau2 (T,SOC)) come from cell_tables.h, generated
 * from the Python identification. Arithmetic follows batt/estimators.py (EKF, est_bias=False).
 */
#ifndef BATT_EKF_H
#define BATT_EKF_H

#define EKF_NX 3

typedef struct {
    double q_ah;        /* capacity used by the filter [Ah] */
    double sigma_v;     /* measurement noise std [V] */
    double sigma_i;     /* current noise std for SOC process noise [A] */
    double sigma_vrc;   /* RC-state random-walk std per step [V] */
} ekf_config_t;

typedef struct {
    ekf_config_t cfg;
    double x[EKF_NX];
    double P[EKF_NX][EKF_NX];
} ekf_t;

void ekf_init(ekf_t *f, const ekf_config_t *cfg, double soc0, double p0_soc);
/* Correct the prior for this sample with v, return the posterior SOC, then predict the
 * prior for the next sample with i (same order as batt/estimators.py). */
double ekf_step(ekf_t *f, double i, double v, double temp, double dt);

/* Table helpers (also used by tests). */
void cell_ocv_and_slope(double soc, double temp, double *ocv, double *slope);
void cell_params(double soc, double temp, double *r0, double r[2], double tau[2]);

#endif
