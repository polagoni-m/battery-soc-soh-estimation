"""SOC estimators: Coulomb counting, EKF, UKF and a bias-augmented EKF.

All filters share the Thevenin model of batt.ecm (I > 0 = discharge):
    x = [SOC, v_1 .. v_n]            (+ optional current-sensor bias b)
    SOC' = SOC - dt (i_meas - b) / (3600 Q)
    v_j' = a_j v_j + R_j (1 - a_j) (i_meas - b)
    y    = OCV(SOC, T) - R0 (i_meas - b) - sum v_j
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

from .ecm import EcmParams
from .ocv import OcvTable

@dataclass
class Tuning:
    sigma_v: float = 0.03          # measurement noise std [V] (dominated by model error)
    sigma_i: float = 0.05          # current noise std used in process noise [A]
    sigma_vrc: float = 2e-4        # RC-state random walk std per step [V]
    sigma_bias: float = 2e-5       # bias random walk std per step [A] (augmented filter only)
    p0_soc: float = 0.2            # initial SOC std (filter does not know the true error)
    p0_bias: float = 0.2           # initial bias std [A]


class CoulombCounter:
    name = "CC"

    def __init__(self, q_ah: float, soc0: float):
        self.q = q_ah
        self.soc = soc0

    def step(self, i, v, temp, dt):
        soc = self.soc
        self.soc -= dt * i / (3600.0 * self.q)
        return soc


class FastTables:
    """Scalar (pure-Python float) bilinear lookups on uniform SOC grids.

    Same arithmetic as the C implementation (c/src/batt_ekf.c), and ~20x faster per call than
    the vectorised numpy lookups for single samples.
    """

    def __init__(self, p: EcmParams, ocv: OcvTable):
        self.n_rc = p.n_rc
        self.temps = [float(t) for t in p.temps]
        self.ps_h = float(p.soc[1] - p.soc[0])
        self.ps_n = len(p.soc)
        self.r0 = p.r0.tolist()
        self.r = p.r.tolist()
        self.tau = p.tau.tolist()
        self.ot = [float(t) for t in ocv.temps]
        self.os_h = float(ocv.soc[1] - ocv.soc[0])
        self.os_n = len(ocv.soc)
        self.ocv_tab = ocv.ocv.tolist()

    @staticmethod
    def _tidx(temps, T):
        n = len(temps)
        if T <= temps[0]:
            return 0, 0.0
        if T >= temps[-1]:
            return n - 2, 1.0
        j = 0
        while T > temps[j + 1]:
            j += 1
        return j, (T - temps[j]) / (temps[j + 1] - temps[j])

    @staticmethod
    def _sidx(s, h, n):
        if s <= 0.0:
            return 0, 0.0
        k = int(s / h)
        if k > n - 2:
            return n - 2, 1.0
        return k, (s - k * h) / h

    def ocv_and_slope(self, s, T):
        """OCV(s, T) and dOCV/dSOC; linear extrapolation outside 0..1."""
        jt, wt = self._tidx(self.ot, T)
        sc = 0.0 if s < 0.0 else (1.0 if s > 1.0 else s)
        k, ws = self._sidx(sc, self.os_h, self.os_n)
        lo, hi = self.ocv_tab[jt], self.ocv_tab[jt + 1]
        y0 = (1 - wt) * lo[k] + wt * hi[k]
        y1 = (1 - wt) * lo[k + 1] + wt * hi[k + 1]
        slope = (y1 - y0) / self.os_h
        v = y0 + ws * (y1 - y0)
        if s > 1.0 or s < 0.0:
            v += (s - sc) * slope
        return v, slope

    def params(self, s, T):
        """(r0, [r_j], [tau_j]) by bilinear interpolation, clamped to the table range."""
        jt, wt = self._tidx(self.temps, T)
        sc = 0.0 if s < 0.0 else (1.0 if s > 1.0 else s)
        k, ws = self._sidx(sc, self.ps_h, self.ps_n)

        def bil(tab):
            a, b = tab[jt], tab[jt + 1]
            return ((1 - wt) * ((1 - ws) * a[k] + ws * a[k + 1])
                    + wt * ((1 - ws) * b[k] + ws * b[k + 1]))
        return (bil(self.r0), [bil(self.r[j]) for j in range(self.n_rc)],
                [bil(self.tau[j]) for j in range(self.n_rc)])


class _ModelFilter:
    def __init__(self, p: EcmParams, ocv: OcvTable, q_ah: float, soc0: float, tune: Tuning,
                 est_bias: bool = False):
        self.p, self.ocv, self.q, self.tn = p, ocv, q_ah, tune
        self.tab = FastTables(p, ocv)
        self.n_rc = p.n_rc
        self.est_bias = est_bias
        nx = 1 + self.n_rc + (1 if est_bias else 0)
        self.nx = nx
        self.x = np.zeros(nx)
        self.x[0] = soc0
        self.P = np.diag([tune.p0_soc ** 2] + [1e-4] * self.n_rc + ([tune.p0_bias ** 2] if est_bias else []))

    def _Q(self, dt):
        qsoc = (dt * self.tn.sigma_i / (3600.0 * self.q)) ** 2
        q = [qsoc] + [self.tn.sigma_vrc ** 2] * self.n_rc
        if self.est_bias:
            q.append(self.tn.sigma_bias ** 2)
        return np.diag(q)

    def _f(self, x, i, a, b, dt):
        ib = i - (x[-1] if self.est_bias else 0.0)
        y = x.copy()
        y[0] = x[0] - dt * ib / (3600.0 * self.q)
        y[1:1 + self.n_rc] = a * x[1:1 + self.n_rc] + b * ib
        return y

    def _h(self, x, i, r0, temp):
        ib = i - (x[-1] if self.est_bias else 0.0)
        return self._ocv(x[0], temp) - r0 * ib - np.sum(x[1:1 + self.n_rc])

    def _ocv(self, s, temp):
        """Table OCV, linearly extrapolated outside 0..1 (UKF sigma points can land there;
        clamping would flatten the curve and corrupt the cross-covariance)."""
        return self.tab.ocv_and_slope(s, temp)[0]

    def _params(self, temp, dt):
        r0, r, tau = self.tab.params(self.x[0], temp)
        a = np.exp(-dt / np.array(tau))
        r = np.array(r)
        return r0, r, a, r * (1.0 - a)


class EKF(_ModelFilter):
    """Extended Kalman filter. step(i_k, v_k) corrects the prior for sample k with v_k,
    returns the posterior SOC at sample k, then predicts the prior for sample k+1 with i_k."""
    name = "EKF"

    def step(self, i, v, temp, dt):
        r0, r, a, b = self._params(temp, dt)
        # update with the measurement of this sample
        C = np.zeros(self.nx)
        C[0] = self.tab.ocv_and_slope(min(max(self.x[0], 0.0), 1.0), temp)[1]
        C[1:1 + self.n_rc] = -1.0
        if self.est_bias:
            C[-1] = r0
        innov = v - self._h(self.x, i, r0, temp)
        S = C @ self.P @ C + self.tn.sigma_v ** 2
        K = self.P @ C / S
        self.x = self.x + K * innov
        self.P = self.P - np.outer(K, C @ self.P)
        self.P = 0.5 * (self.P + self.P.T)
        soc_post = self.x[0]
        # predict to the next sample
        A = np.eye(self.nx)
        A[1:1 + self.n_rc, 1:1 + self.n_rc] = np.diag(a)
        if self.est_bias:
            A[0, -1] = dt / (3600.0 * self.q)
            A[1:1 + self.n_rc, -1] = -b
        self.x = self._f(self.x, i, a, b, dt)
        self.P = A @ self.P @ A.T + self._Q(dt)
        return soc_post


class UKF(_ModelFilter):
    """Unscented Kalman filter (scaled sigma points, additive noise); same step convention."""
    name = "UKF"

    def __init__(self, *a, alpha: float = 1.0, beta: float = 2.0, kappa: float = 0.0, **k):
        super().__init__(*a, **k)
        n = self.nx
        lam = alpha ** 2 * (n + kappa) - n
        self.c = n + lam
        self.wm = np.full(2 * n + 1, 0.5 / self.c)
        self.wc = self.wm.copy()
        self.wm[0] = lam / self.c
        self.wc[0] = lam / self.c + (1 - alpha ** 2 + beta)

    def _sigma(self):
        try:
            L = np.linalg.cholesky(self.c * self.P)
        except np.linalg.LinAlgError:
            L = np.linalg.cholesky(self.c * (self.P + 1e-12 * np.eye(self.nx)))
        return np.vstack([self.x, self.x + L.T, self.x - L.T])

    def step(self, i, v, temp, dt):
        r0, r, a, b = self._params(temp, dt)
        X = self._sigma()
        Y = np.array([self._h(x, i, r0, temp) for x in X])
        yhat = self.wm @ Y
        dy = Y - yhat
        dx = X - self.x
        S = self.wc @ (dy * dy) + self.tn.sigma_v ** 2
        Pxy = (self.wc * dy) @ dx
        K = Pxy / S
        self.x = self.x + K * (v - yhat)
        self.P = self.P - np.outer(K, K) * S
        self.P = 0.5 * (self.P + self.P.T)
        soc_post = self.x[0]
        X = self._sigma()
        Xp = np.array([self._f(x, i, a, b, dt) for x in X])
        self.x = self.wm @ Xp
        d = Xp - self.x
        self.P = (self.wc[:, None] * d).T @ d + self._Q(dt)
        return soc_post


def run_filter(filt, i, v, temp, dt: float = 1.0):
    """Run a filter over a record. Returns (soc_est, mean runtime per step [s])."""
    n = len(i)
    out = np.empty(n)
    temp = np.broadcast_to(np.asarray(temp, float), (n,))
    t0 = time.perf_counter()
    for k in range(n):
        out[k] = filt.step(float(i[k]), float(v[k]), float(temp[k]), dt)
    return out, (time.perf_counter() - t0) / n


def metrics(t, est, ref, band: float = 0.02, hold: float = 600.0):
    """RMSE / max error / convergence time (first time after which |err| < band for >= hold s
    or until the end of the record)."""
    err = est - ref
    ae = np.abs(err)
    tconv = np.nan
    inside = ae < band
    # last exit from the band before each sample
    n = len(t)
    k = 0
    while k < n:
        if inside[k]:
            j = k
            while j < n and inside[j]:
                j += 1
            if j == n or t[j - 1] - t[k] >= hold:
                tconv = float(t[k] - t[0])
                break
            k = j
        else:
            k += 1
    after = (t - t[0]) >= (tconv if np.isfinite(tconv) else np.inf)
    return {"rmse": float(np.sqrt(np.mean(err ** 2))), "max_abs": float(np.max(ae)),
            "rmse_after_conv": float(np.sqrt(np.mean(err[after] ** 2))) if np.any(after) else float("nan"),
            "max_after_conv": float(np.max(ae[after])) if np.any(after) else float("nan"),
            "final_abs": float(ae[-1]), "t_conv_s": tconv}
