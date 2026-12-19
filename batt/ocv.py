"""Open-circuit-voltage (OCV) vs state-of-charge (SOC) extraction and fitting.

The OCV curve comes from the C/20 (0.15 A) discharge and charge in the LG HG2 data.
Each branch is mapped onto SOC 0..1 by its own Ah throughput between the voltage limits
(the CV tail of the charge is dropped), and the two branches are averaged. Averaging cancels
most of the ohmic drop at C/20 and splits the charge/discharge hysteresis.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

SOC_GRID = np.linspace(0.0, 1.0, 201)


@dataclass
class OcvTable:
    """OCV lookup on a uniform SOC grid; one row per temperature (degC)."""
    temps: np.ndarray          # (nT,)
    soc: np.ndarray            # (nS,) uniform 0..1
    ocv: np.ndarray            # (nT, nS)
    q_ah: np.ndarray           # (nT,) C/20 discharge capacity at each temperature

    def _row(self, temp: float):
        T = np.clip(temp, self.temps[0], self.temps[-1])
        j = int(np.clip(np.searchsorted(self.temps, T) - 1, 0, len(self.temps) - 2))
        w = (T - self.temps[j]) / (self.temps[j + 1] - self.temps[j])
        return (1 - w) * self.ocv[j] + w * self.ocv[j + 1]

    def __call__(self, soc, temp: float = 25.0):
        return np.interp(soc, self.soc, self._row(temp))

    def docv(self, soc, temp: float = 25.0):
        """Slope dOCV/dSOC of the piecewise-linear table (V per unit SOC)."""
        row = self._row(temp)
        h = self.soc[1] - self.soc[0]
        k = np.clip(np.floor(np.asarray(soc) / h).astype(int), 0, len(self.soc) - 2)
        return (row[k + 1] - row[k]) / h

    def capacity(self, temp: float) -> float:
        return float(np.interp(temp, self.temps, self.q_ah))

    def corrected(self, rest_by_temp: dict) -> "OcvTable":
        """Shift each temperature row by a smooth offset curve so it passes through measured
        rested-OCV points (e.g. the voltage after the 1 h rests in an HPPC test).

        rest_by_temp: {temp: (soc_points, measured_minus_table_V)}. Between points the offset
        is linearly interpolated; beyond the outermost points it is held constant.
        """
        new = self.ocv.copy()
        for j, T in enumerate(self.temps):
            if float(T) not in rest_by_temp:
                continue
            sp, off = rest_by_temp[float(T)]
            o = np.argsort(sp)
            new[j] = make_monotone(new[j] + np.interp(self.soc, np.asarray(sp)[o], np.asarray(off)[o]))
        return OcvTable(self.temps, self.soc, new, self.q_ah)


def branches_from_c20(t, i, v, ah):
    """Split a C/20 test into (soc_dis, v_dis, soc_ch, v_ch, q_dis_ah).

    i > 0 is discharge. Returns each branch with SOC increasing.
    """
    dis = i > 0.05
    ch = i < -0.05
    # discharge branch: first contiguous discharge block
    di = np.flatnonzero(dis)
    d0, d1 = di[0], di[np.flatnonzero(np.diff(di) > 1)[0]] if np.any(np.diff(di) > 1) else di[-1]
    ah_d = ah[d0:d1 + 1]
    q_dis = ah_d[0] - ah_d[-1]
    soc_d = 1.0 - (ah_d[0] - ah_d) / q_dis
    v_d = v[d0:d1 + 1]
    # charge branch: the CC part (stop when voltage first reaches 4.195 V)
    ci = np.flatnonzero(ch)
    ci = ci[ci > d1]
    c0 = ci[0]
    c1 = ci[np.flatnonzero(v[ci] >= 4.195)[0]] if np.any(v[ci] >= 4.195) else ci[-1]
    ah_c = ah[c0:c1 + 1]
    soc_c = (ah_c - ah_c[0]) / (ah_c[-1] - ah_c[0])
    v_c = v[c0:c1 + 1]
    return soc_d[::-1], v_d[::-1], soc_c, v_c, float(q_dis)


def average_branches(soc_d, v_d, soc_c, v_c, grid=SOC_GRID):
    vd = np.interp(grid, soc_d, v_d)
    vc = np.interp(grid, soc_c, v_c)
    return 0.5 * (vd + vc), vd, vc


def make_monotone(v):
    """Enforce non-decreasing OCV (tiny noise wiggles would flip the EKF slope sign)."""
    return np.maximum.accumulate(v)


# --------------------------------------------------------------- parametric OCV models
def _basis(soc, kind: str):
    s = np.clip(soc, 0.005, 0.995)
    cols = [np.ones_like(s), 1.0 / s, s, np.log(s), np.log(1.0 - s)]  # Plett "combined" model
    if kind == "combined+poly":
        cols += [s ** 2, s ** 3, s ** 4, s ** 5]
    return np.stack(cols, axis=1)


def fit_parametric(soc, v, kind: str = "combined", soc_range=(0.02, 0.98)):
    """Linear least-squares fit of an analytic OCV model. Returns (coeffs, rmse_V on fit range)."""
    m = (soc >= soc_range[0]) & (soc <= soc_range[1])
    A = _basis(soc[m], kind)
    k, *_ = np.linalg.lstsq(A, v[m], rcond=None)
    r = A @ k - v[m]
    return k, float(np.sqrt(np.mean(r ** 2)))


def eval_parametric(k, soc, kind: str = "combined"):
    return _basis(np.asarray(soc, float), kind) @ k
