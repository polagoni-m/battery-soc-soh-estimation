"""Predictive current and power limits (state of power) from the coupled electro-thermal model.

A limit is the largest constant current that, held for the whole horizon from the present state
[SOC, v_1, v_2, T], keeps every predicted sample inside the voltage, SOC, temperature and (for
charging) charge-rate envelope, and is below the derated current rating. It is found by
bisection on the same equations as batt.thermal.CoupledCell, so the change of resistance with
SOC and temperature during the pulse is included.

Current sign inside this module follows the package (I > 0 = discharge); limits are returned as
magnitudes.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from .estimators import FastTables
from .thermal import OneState, step_heat

NONE, VOLTAGE, SOC, TEMPERATURE, RATING, PLATING = 0, 1, 2, 3, 4, 5
CONSTRAINT_NAMES = {NONE: "none", VOLTAGE: "voltage", SOC: "soc", TEMPERATURE: "temperature",
                    RATING: "current_rating", PLATING: "charge_rate_curve"}


@dataclass(frozen=True)
class LimitConfig:
    v_min: float = 2.80             # discharge voltage limit [V] (lower limit of the LG HPPC test)
    v_max: float = 4.20             # charge voltage limit [V]
    soc_min: float = 0.05
    soc_max: float = 1.00
    t_max: float = 55.0             # cell temperature limit [degC] (BMS over-temperature fault: 60)
    t_margin: float = 0.9           # subtracted from t_max: largest under-prediction of the thermal
                                    # model on the TRAINING cycles, rounded up to 0.1 [degC]
    i_max_dis: float = 20.0         # current ratings [A], derated below
    i_max_chg: float = 6.0
    t_derate_start: float = 50.0    # rating falls linearly from here to zero at t_max
    t_chg_zero: float = 0.0         # no charging at or below
    t_chg_full: float = 10.0        # full charge rating at or above
    n_bisect: int = 24
    dt: float = 1.0                 # prediction step [s]
    # optional charge-rate curve (uniform SOC grid 0..1, C-rate relative to present capacity)
    chg_c_rate: tuple = field(default=())


@dataclass(frozen=True)
class CellState:
    soc: float
    v1: float = 0.0
    v2: float = 0.0
    temp: float = 25.0
    t_amb: float = 25.0


def resistance_scale(soh: float, growth: float) -> float:
    """R/R_fresh = 1 + growth (1 - SOH)."""
    return 1.0 + growth * (1.0 - soh)


def _ramp(x, full, zero):
    f = (x - zero) / (full - zero)
    return 0.0 if f < 0.0 else (1.0 if f > 1.0 else f)


def rating(cfg: LimitConfig, temp: float, charge: bool) -> float:
    f = _ramp(temp, cfg.t_derate_start, cfg.t_max)
    if charge:
        return cfg.i_max_chg * f * _ramp(temp, cfg.t_chg_full, cfg.t_chg_zero)
    return cfg.i_max_dis * f


def charge_rate_cap(curve, soc: float) -> float:
    """Linear interpolation of the charge-rate curve on its uniform 0..1 SOC grid."""
    n = len(curve)
    s = min(max(soc, 0.0), 1.0) * (n - 1)
    k = min(int(s), n - 2)
    return curve[k] + (s - k) * (curve[k + 1] - curve[k])


class Limiter:
    def __init__(self, tab: FastTables, th: OneState, cfg: LimitConfig | None = None,
                 q_ah: float = 3.0, r_scale: float = 1.0):
        self.tab, self.th, self.cfg = tab, th, cfg or LimitConfig()
        self.q_ah, self.rs = float(q_ah), float(r_scale)
        self.at, self.bt = th.discrete(self.cfg.dt)

    def predict(self, x: CellState, i: float, horizon: float, charge: bool):
        """Hold current i over the horizon. Returns (violated constraint or NONE, lowest voltage).

        charge selects the set of limits. It is passed explicitly because the sign of i cannot tell
        the direction of a zero-current request."""
        c, dt, tab = self.cfg, self.cfg.dt, self.tab
        n = int(horizon / dt + 0.5)
        soc, v1, v2, temp = x.soc, x.v1, x.v2, x.temp
        lo = 1e9
        for k in range(n + 1):
            s = 0.0 if soc < 0.0 else (1.0 if soc > 1.0 else soc)
            r0, r, tau = tab.params(s, temp)
            r0 *= self.rs
            r1, r2 = self.rs * r[0], self.rs * r[1]
            v = tab.ocv_and_slope(s, temp)[0] - r0 * i - (v1 + v2)
            if v < lo:
                lo = v
            if (v > c.v_max) if charge else (v < c.v_min):
                return VOLTAGE, lo
            if (soc > c.soc_max) if charge else (soc < c.soc_min):
                return SOC, lo
            if temp > c.t_max - c.t_margin:
                return TEMPERATURE, lo
            if charge and c.chg_c_rate and -i > self.q_ah * charge_rate_cap(c.chg_c_rate, soc):
                return PLATING, lo
            if k == n:
                break
            a = (math.exp(-dt / tau[0]), math.exp(-dt / tau[1]))
            q = step_heat(i, r0, (r1, r2), tau, a, (v1, v2), dt)
            v1 = a[0] * v1 + r1 * (1.0 - a[0]) * i
            v2 = a[1] * v2 + r2 * (1.0 - a[1]) * i
            soc -= dt * i / (3600.0 * self.q_ah)
            temp = x.t_amb + self.at * (temp - x.t_amb) + self.bt * q
        return NONE, lo

    def limit(self, x: CellState, horizon: float, charge: bool = False):
        """Returns (current magnitude [A], sustained power [W], binding constraint).

        Power = current x the lowest predicted voltage of the horizon, i.e. the power available
        at every instant of the pulse."""
        sg = -1.0 if charge else 1.0
        cap = rating(self.cfg, x.temp, charge)
        why, lo = self.predict(x, sg * cap, horizon, charge)
        if why == NONE:
            return cap, cap * lo, RATING
        bad, good, v_good = cap, 0.0, 0.0
        w0, v0 = self.predict(x, 0.0, horizon, charge)
        if w0 != NONE:
            return 0.0, 0.0, w0
        v_good = v0
        for _ in range(self.cfg.n_bisect):
            mid = 0.5 * (good + bad)
            w, v = self.predict(x, sg * mid, horizon, charge)
            if w == NONE:
                good, v_good = mid, v
            else:
                bad, why = mid, w
        return good, good * v_good, why

    def closed_form(self, x: CellState, horizon: float, charge: bool = False):
        """One-shot limit with parameters frozen at the present state (no iteration):
        I = (OCV - sum a_j^n v_j - V_lim) / (R0 + sum R_j (1 - a_j^n) + H OCV' / (3600 Q)),
        capped by the SOC range and the derated rating; no temperature prediction."""
        c = self.cfg
        s = min(max(x.soc, 0.0), 1.0)
        r0, r, tau = self.tab.params(s, x.temp)
        ocv, sl = self.tab.ocv_and_slope(s, x.temp)
        e = [math.exp(-horizon / t) for t in tau]
        rt = self.rs * (r0 + r[0] * (1 - e[0]) + r[1] * (1 - e[1])) + horizon * sl / (3600.0 * self.q_ah)
        head = ocv - (e[0] * x.v1 + e[1] * x.v2) - (c.v_max if charge else c.v_min)
        i = head / rt * (-1.0 if charge else 1.0)
        room = (c.soc_max - x.soc) if charge else (x.soc - c.soc_min)
        i = min(i, room * 3600.0 * self.q_ah / horizon, rating(c, x.temp, charge))
        return max(i, 0.0)
