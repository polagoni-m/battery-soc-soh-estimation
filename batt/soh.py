"""State-of-health (capacity fade) estimation and end-of-life prediction.

Works on per-cell characterisation data (Oxford Battery Degradation Dataset 1 layout):
for each checkpoint, a 1C discharge (reference capacity) and a ~C/18 pseudo-OCV charge
(used for features). Everything here is plain numpy so it is easy to port.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

V_GRID = np.arange(3.40, 4.181, 0.005)   # voltage grid for incremental-capacity analysis


# ------------------------------------------------------------------ features
def capacity_from_discharge(q_mah: np.ndarray) -> float:
    return float(np.nanmax(q_mah) - np.nanmin(q_mah))


def q_of_v(v: np.ndarray, q: np.ndarray, grid=V_GRID) -> np.ndarray:
    """Charge throughput as a function of voltage on a charge curve (q relative to start)."""
    v = np.maximum.accumulate(np.asarray(v, float))
    q = np.asarray(q, float) - q[0]
    vu, idx = np.unique(v, return_index=True)
    return np.interp(grid, vu, q[idx], left=np.nan, right=np.nan)


def ica(v, q, grid=V_GRID, smooth_mv: float = 15.0):
    """Incremental capacity dQ/dV [mAh/V] on the voltage grid, Gaussian-smoothed."""
    qg = q_of_v(v, q, grid)
    ok = np.isfinite(qg)
    qg = np.interp(grid, grid[ok], qg[ok])
    dq = np.gradient(qg, grid)
    h = grid[1] - grid[0]
    sig = smooth_mv * 1e-3 / h
    k = np.arange(-int(4 * sig), int(4 * sig) + 1)
    w = np.exp(-0.5 * (k / sig) ** 2)
    w /= w.sum()
    return np.convolve(np.pad(dq, len(k) // 2, mode="edge"), w, mode="valid")


def features(v, q, window=(3.60, 3.95)):
    """Feature vector from one pseudo-OCV charge curve:
    [partial-charge capacity in `window` (mAh), main ICA peak height (mAh/V),
     main ICA peak voltage (V), ICA area 3.8-4.0 V (mAh)]."""
    qg = q_of_v(v, q)
    lo, hi = np.interp(window, V_GRID, qg)
    dq = ica(v, q)
    m = (V_GRID > 3.60) & (V_GRID < 3.95)
    j = np.flatnonzero(m)[np.argmax(dq[m])]
    m2 = (V_GRID >= 3.8) & (V_GRID <= 4.0)
    area = float(np.sum(dq[m2]) * (V_GRID[1] - V_GRID[0]))
    return np.array([hi - lo, dq[j], V_GRID[j], area])


FEATURE_NAMES = ["partial_q_3p60_3p95_mah", "ica_peak_height", "ica_peak_v", "ica_area_3p8_4p0_mah"]


# ------------------------------------------------------------------ regression
@dataclass
class Ridge:
    alpha: float = 1e-3
    mu: np.ndarray | None = None
    sd: np.ndarray | None = None
    w: np.ndarray | None = None
    b: float = 0.0

    def fit(self, X, y):
        X = np.asarray(X, float)
        self.mu, self.sd = X.mean(0), X.std(0) + 1e-12
        Z = (X - self.mu) / self.sd
        self.b = float(np.mean(y))
        n = Z.shape[1]
        self.w = np.linalg.solve(Z.T @ Z + self.alpha * len(y) * np.eye(n), Z.T @ (np.asarray(y) - self.b))
        return self

    def predict(self, X):
        return ((np.asarray(X, float) - self.mu) / self.sd) @ self.w + self.b


class ScalarRLS:
    """Recursive least squares for y = theta * x with exponential forgetting.
    Used for capacity: y = delta Ah, x = delta SOC, theta = capacity."""

    def __init__(self, theta0: float, p0: float, lam: float = 0.98):
        self.theta, self.p, self.lam = theta0, p0, lam

    def update(self, x: float, y: float) -> float:
        k = self.p * x / (self.lam + x * self.p * x)
        self.theta += k * (y - x * self.theta)
        self.p = (self.p - k * x * self.p) / self.lam
        return self.theta


def soc_from_ocv_map(v, ocv_v, ocv_soc):
    return np.interp(v, ocv_v, ocv_soc)


# ------------------------------------------------------------------ end-of-life prediction
def eol_crossing(cycles, soh, thr: float = 0.8) -> float:
    """First cycle (linear interpolation) at which SOH falls below thr; nan if never."""
    cycles = np.asarray(cycles, float)
    soh = np.asarray(soh, float)
    below = np.flatnonzero(soh < thr)
    if len(below) == 0:
        return float("nan")
    k = below[0]
    if k == 0:
        return float(cycles[0])
    c0, c1, s0, s1 = cycles[k - 1], cycles[k], soh[k - 1], soh[k]
    return float(c0 + (s0 - thr) * (c1 - c0) / (s0 - s1))


def fit_power_law(cycles, soh):
    """Least squares fit of 1 - SOH = a * (n/1000)^b on n > 0 (log-linear). Returns (a, b)."""
    n = np.asarray(cycles, float) / 1000.0
    d = 1.0 - np.asarray(soh, float)
    m = (n > 0) & (d > 1e-4)
    A = np.stack([np.ones(m.sum()), np.log(n[m])], 1)
    (la, b), *_ = np.linalg.lstsq(A, np.log(d[m]), rcond=None)
    return float(np.exp(la)), float(b)


def map_power_law(cycles, soh, prior_mean, prior_cov, sigma_log: float = 0.15):
    """MAP estimate of (log a, b) under a Gaussian prior learnt from training cells.
    Observation model: log(1 - SOH) = log a + b log(n/1000) + e, e ~ N(0, sigma_log^2)."""
    n = np.asarray(cycles, float) / 1000.0
    d = 1.0 - np.asarray(soh, float)
    m = (n > 0) & (d > 1e-4)
    A = np.stack([np.ones(m.sum()), np.log(n[m])], 1)
    y = np.log(d[m])
    Pi = np.linalg.inv(prior_cov)
    H = A.T @ A / sigma_log ** 2 + Pi
    g = A.T @ y / sigma_log ** 2 + Pi @ prior_mean
    th = np.linalg.solve(H, g)
    return float(np.exp(th[0])), float(th[1])


def power_law_eol(a: float, b: float, thr: float = 0.8) -> float:
    """Cycle at which a * (n/1000)^b reaches 1 - thr."""
    if a <= 0 or b <= 0:
        return float("inf")
    return 1000.0 * ((1.0 - thr) / a) ** (1.0 / b)


def linear_eol(cycles, soh, thr: float = 0.8, last_n: int = 5) -> float:
    """Linear extrapolation of the last `last_n` checkpoints."""
    c = np.asarray(cycles, float)[-last_n:]
    s = np.asarray(soh, float)[-last_n:]
    k, b0 = np.polyfit(c, s, 1)
    if k >= 0:
        return float("inf")
    return float((thr - b0) / k)
