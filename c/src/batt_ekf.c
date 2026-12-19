#include "batt_ekf.h"

#include <math.h>

#include "cell_tables.h"

static void tidx(const double *temps, int n, double T, int *j, double *w)
{
    if (T <= temps[0]) { *j = 0; *w = 0.0; return; }
    if (T >= temps[n - 1]) { *j = n - 2; *w = 1.0; return; }
    int k = 0;
    while (T > temps[k + 1]) { k++; }
    *j = k;
    *w = (T - temps[k]) / (temps[k + 1] - temps[k]);
}

static void sidx(double s, double h, int n, int *k, double *w)
{
    if (s <= 0.0) { *k = 0; *w = 0.0; return; }
    int kk = (int)(s / h);
    if (kk > n - 2) { *k = n - 2; *w = 1.0; return; }
    *k = kk;
    *w = (s - kk * h) / h;
}

static double clamp01(double s) { return s < 0.0 ? 0.0 : (s > 1.0 ? 1.0 : s); }

void cell_ocv_and_slope(double s, double T, double *ocv, double *slope)
{
    int jt, k;
    double wt, ws;
    tidx(OCV_TEMPS, OCV_NT, T, &jt, &wt);
    double sc = clamp01(s);
    sidx(sc, OCV_SOC_STEP, OCV_NS, &k, &ws);
    const double *lo = &OCV_TAB[jt * OCV_NS];
    const double *hi = &OCV_TAB[(jt + 1) * OCV_NS];
    double y0 = (1 - wt) * lo[k] + wt * hi[k];
    double y1 = (1 - wt) * lo[k + 1] + wt * hi[k + 1];
    double sl = (y1 - y0) / OCV_SOC_STEP;
    double v = y0 + ws * (y1 - y0);
    if (s > 1.0 || s < 0.0) { v += (s - sc) * sl; }
    *ocv = v;
    *slope = sl;
}

static double bil(const double *tab, int jt, double wt, int k, double ws)
{
    const double *a = &tab[jt * PAR_NS];
    const double *b = &tab[(jt + 1) * PAR_NS];
    return (1 - wt) * ((1 - ws) * a[k] + ws * a[k + 1]) + wt * ((1 - ws) * b[k] + ws * b[k + 1]);
}

void cell_params(double s, double T, double *r0, double r[2], double tau[2])
{
    int jt, k;
    double wt, ws;
    tidx(PAR_TEMPS, PAR_NT, T, &jt, &wt);
    sidx(clamp01(s), PAR_SOC_STEP, PAR_NS, &k, &ws);
    *r0 = bil(PAR_R0, jt, wt, k, ws);
    for (int j = 0; j < 2; j++) {
        r[j] = bil(&PAR_R[j * PAR_NT * PAR_NS], jt, wt, k, ws);
        tau[j] = bil(&PAR_TAU[j * PAR_NT * PAR_NS], jt, wt, k, ws);
    }
}

void ekf_init(ekf_t *f, const ekf_config_t *cfg, double soc0, double p0_soc)
{
    f->cfg = *cfg;
    for (int i = 0; i < EKF_NX; i++) {
        f->x[i] = 0.0;
        for (int j = 0; j < EKF_NX; j++) { f->P[i][j] = 0.0; }
    }
    f->x[0] = soc0;
    f->P[0][0] = p0_soc * p0_soc;
    f->P[1][1] = 1e-4;
    f->P[2][2] = 1e-4;
}

double ekf_step(ekf_t *f, double i, double v, double temp, double dt)
{
    double r0, r[2], tau[2], a[EKF_NX], b[2];
    cell_params(f->x[0], temp, &r0, r, tau);
    a[0] = 1.0;
    for (int j = 0; j < 2; j++) {
        a[j + 1] = exp(-dt / tau[j]);
        b[j] = r[j] * (1.0 - a[j + 1]);
    }
    double *x = f->x;
    /* update with the measurement of this sample */
    double ocv, slope, dummy;
    cell_ocv_and_slope(clamp01(x[0]), temp, &dummy, &slope);
    cell_ocv_and_slope(x[0], temp, &ocv, &dummy);
    double C[EKF_NX] = {slope, -1.0, -1.0};
    double innov = v - ((ocv - r0 * i) - (x[1] + x[2]));
    double CP[EKF_NX], K[EKF_NX];
    for (int n = 0; n < EKF_NX; n++) {
        CP[n] = C[0] * f->P[0][n] + C[1] * f->P[1][n] + C[2] * f->P[2][n];
    }
    double S = CP[0] * C[0] + CP[1] * C[1] + CP[2] * C[2] + f->cfg.sigma_v * f->cfg.sigma_v;
    for (int m = 0; m < EKF_NX; m++) {
        K[m] = (f->P[m][0] * C[0] + f->P[m][1] * C[1] + f->P[m][2] * C[2]) / S;
    }
    for (int m = 0; m < EKF_NX; m++) { x[m] = x[m] + K[m] * innov; }
    for (int m = 0; m < EKF_NX; m++) {
        for (int n = 0; n < EKF_NX; n++) { f->P[m][n] = f->P[m][n] - K[m] * CP[n]; }
    }
    for (int m = 0; m < EKF_NX; m++) {
        for (int n = m + 1; n < EKF_NX; n++) {
            double s = 0.5 * (f->P[m][n] + f->P[n][m]);
            f->P[m][n] = s;
            f->P[n][m] = s;
        }
    }
    double soc_post = x[0];
    /* predict to the next sample */
    double x0 = x[0] - dt * i / (3600.0 * f->cfg.q_ah);
    double x1 = a[1] * x[1] + b[0] * i;
    double x2 = a[2] * x[2] + b[1] * i;
    x[0] = x0; x[1] = x1; x[2] = x2;
    double qd[EKF_NX];
    double t = dt * f->cfg.sigma_i / (3600.0 * f->cfg.q_ah);
    qd[0] = t * t;
    qd[1] = f->cfg.sigma_vrc * f->cfg.sigma_vrc;
    qd[2] = qd[1];
    for (int m = 0; m < EKF_NX; m++) {
        for (int n = 0; n < EKF_NX; n++) {
            f->P[m][n] = (a[m] * f->P[m][n]) * a[n] + (m == n ? qd[m] : 0.0);
        }
    }
    return soc_post;
}
