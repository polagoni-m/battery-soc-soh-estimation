"""Reduced-order cell thermal models and the coupled electro-thermal 2RC plant.

Heat (I > 0 = discharge), from the equivalent circuit of batt.ecm:
    q = I^2 R0 + sum_j v_j^2 / R_j          [W], averaged exactly over each zero-order-hold step
(the power dissipated in the resistors; the entropic term I T dU/dT is left out, see
docs/DESIGN_NOTES.md).

One state (surface node = cell):   C dT/dt = q - (T - Ta) / R
Two states (core c, surface s):    Cc dTc/dt = q - (Tc - Ts) / Rcs
                                   Cs dTs/dt = (Tc - Ts) / Rcs - (Ts - Ta) / Rsa
Both are discretised exactly for heat held over the step.

With heat entering the core and only the surface measured, the two-state model has the transfer
function  Ts/q = Rsa / (Cs Cc Rcs Rsa s^2 + (Cc Rcs + Cc Rsa + Cs Rsa) s + 1):  three coefficients
for four parameters. Surface data alone therefore cannot fix the core-to-surface split
(TwoState.equivalent returns another member of the same family).
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass

import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.signal import lfilter
from scipy.stats import t as student_t

from .ecm import EcmParams
from .estimators import FastTables
from .ocv import OcvTable


@dataclass(frozen=True)
class OneState:
    c: float                # effective heat capacity [J/K]
    r: float                # cell-to-ambient thermal resistance [K/W]
    names = ("c", "r")

    def discrete(self, dt):
        a = math.exp(-dt / (self.r * self.c))
        return a, self.r * (1.0 - a)

    def surface_filter(self, dt):
        a, b = self.discrete(dt)
        return [0.0, b], [1.0, -a]


@dataclass(frozen=True)
class TwoState:
    cc: float               # core heat capacity [J/K]
    cs: float               # surface heat capacity [J/K]
    rcs: float              # core-to-surface resistance [K/W]
    rsa: float              # surface-to-ambient resistance [K/W]
    names = ("cc", "cs", "rcs", "rsa")

    def discrete(self, dt):
        """x = [Tc - Ta, Ts - Ta]; returns (Ad 2x2, Bd 2) for heat held over dt."""
        m = np.zeros((3, 3))
        m[0] = [-1 / (self.rcs * self.cc), 1 / (self.rcs * self.cc), 1 / self.cc]
        m[1, :2] = [1 / (self.rcs * self.cs), -1 / (self.rcs * self.cs) - 1 / (self.rsa * self.cs)]
        e = expm(m * dt)
        return e[:2, :2], e[:2, 2]

    def identifiable(self):
        """The three coefficients that surface data can determine: DC gain [K/W], s [s], s^2 [s^2]."""
        return (self.rsa, self.cc * self.rcs + self.cc * self.rsa + self.cs * self.rsa,
                self.cs * self.cc * self.rcs * self.rsa)

    def equivalent(self, cs: float) -> "TwoState":
        """The model with surface capacity cs and exactly the same heat-to-surface response."""
        g, b1, b2 = self.identifiable()
        x = b2 / (cs * g)                       # Cc Rcs
        cc = (b1 - x - cs * g) / g
        return TwoState(cc, cs, x / cc, g)

    def surface_filter(self, dt):
        a, b = self.discrete(dt)
        return ([0.0, b[1], a[1, 0] * b[0] - a[0, 0] * b[1]],
                [1.0, -(a[0, 0] + a[1, 1]), a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]])


def load_params(path):
    d = json.loads(open(path).read())
    return {"one_state": OneState(**d["one_state"]), "two_state": TwoState(**d["two_state"])}


def surface_temperature(th, q, t_amb: float, dt: float = 1.0):
    """Surface temperature at each sample for a heat record q [W], from equilibrium at t_amb."""
    num, den = th.surface_filter(dt)
    return t_amb + lfilter(num, den, q)


def step_heat(i, r0, r, tau, a, v, dt):
    """Mean dissipated power over one ZOH step [W]; v = RC voltages at the start of the step."""
    q = i * i * r0
    for j in range(len(r)):
        e = v[j] - r[j] * i                         # v(t) = R I + e exp(-t/tau)
        q += (r[j] * i * i + 2.0 * i * e * tau[j] * (1.0 - a[j]) / dt
              + e * e * tau[j] * (1.0 - a[j] * a[j]) / (2.0 * dt * r[j]))
    return q


class CoupledCell:
    """2RC equivalent circuit and one-state thermal model, stepped together.

    Temperature sets R0, R_j, tau_j and OCV; the circuit's dissipation heats the cell.
    r_scale multiplies every resistance (ageing); q_ah is the capacity used for SOC.
    Same arithmetic as c/src/batt_thermal.c.
    """

    def __init__(self, p: EcmParams, ocv: OcvTable, th: OneState, q_ah: float, soc0: float,
                 t_amb: float, t0: float | None = None, dt: float = 1.0, r_scale: float = 1.0,
                 tab: FastTables | None = None):
        self.tab = tab or FastTables(p, ocv)
        self.th, self.q_ah, self.dt, self.rs = th, float(q_ah), float(dt), float(r_scale)
        self.ta = float(t_amb)
        self.at, self.bt = th.discrete(dt)
        self.soc = float(soc0)
        self.v = [0.0] * self.tab.n_rc
        self.temp = self.ta if t0 is None else float(t0)
        self.heat = 0.0

    def terminal(self, i):
        """Terminal voltage at the present state for current i."""
        s = min(max(self.soc, 0.0), 1.0)
        r0, _, _ = self.tab.params(s, self.temp)
        return self.tab.ocv_and_slope(s, self.temp)[0] - self.rs * r0 * i - sum(self.v)

    def step(self, i, temp_override=None):
        """Return (v, soc, temp) at this sample, then advance one step with current i.

        temp_override replaces the cell temperature for this sample (prescribed-temperature runs).
        """
        if temp_override is not None:
            self.temp = float(temp_override)
        i = float(i)
        dt = self.dt
        s = min(max(self.soc, 0.0), 1.0)
        r0, r, tau = self.tab.params(s, self.temp)
        r0 *= self.rs
        r = [self.rs * x for x in r]
        out = (self.tab.ocv_and_slope(s, self.temp)[0] - r0 * i - sum(self.v), self.soc, self.temp)
        a = [math.exp(-dt / x) for x in tau]
        self.heat = step_heat(i, r0, r, tau, a, self.v, dt)
        self.v = [a[j] * self.v[j] + r[j] * (1.0 - a[j]) * i for j in range(len(r))]
        self.soc -= dt * i / (3600.0 * self.q_ah)
        self.temp = self.ta + self.at * (self.temp - self.ta) + self.bt * self.heat
        return out


def simulate_coupled(p, ocv, th, i, q_ah, soc0, t_amb, dt=1.0, r_scale=1.0, temp=None, tab=None):
    """Open-loop run. temp=None: the thermal model sets the cell temperature (coupled);
    otherwise a scalar or per-sample prescribed temperature. Returns dict of arrays."""
    cell = CoupledCell(p, ocv, th, q_ah, soc0, t_amb, dt=dt, r_scale=r_scale, tab=tab)
    n = len(i)
    pres = None if temp is None else np.broadcast_to(np.asarray(temp, float), (n,)).tolist()
    ii = np.asarray(i, float).tolist()
    out = np.empty((n, 4))
    for k in range(n):
        v, s, t = cell.step(ii[k], None if pres is None else pres[k])
        out[k] = v, s, t, cell.heat
    return {"v": out[:, 0], "soc": out[:, 1], "temp": out[:, 2], "heat": out[:, 3]}


def fit(cls, runs, x0, dt: float = 1.0):
    """Least-squares fit of OneState / TwoState to runs = [(q, t_surface, t_amb), ...].

    Every sample has equal weight; parameters are fitted in log space."""
    def res(x):
        th = cls(*np.exp(x))
        return np.concatenate([surface_temperature(th, q, ta, dt) - t for q, t, ta in runs])

    sol = least_squares(res, np.log(x0), bounds=(np.log(1e-2), np.log(1e4)), x_scale="jac")
    return cls(*(float(v) for v in np.exp(sol.x))), float(np.sqrt(np.mean(sol.fun ** 2)))


def profile(cls, best, name, values, runs, dt: float = 1.0):
    """Training RMSE when one parameter is held at each value and the others are refitted."""
    k = cls.names.index(name)
    x_best = np.log([getattr(best, n) for n in cls.names])
    free = [j for j in range(len(cls.names)) if j != k]
    out = []
    for val in values:
        def full(xf, val=val):
            x = x_best.copy()
            x[free] = xf
            x[k] = np.log(val)
            return cls(*np.exp(x))

        def res(xf):
            return np.concatenate([surface_temperature(full(xf), q, ta, dt) - t for q, t, ta in runs])
        sol = least_squares(res, x_best[free], bounds=(np.log(1e-2), np.log(1e4)), x_scale="jac")
        out.append(float(np.sqrt(np.mean(sol.fun ** 2))))
    return out


def jackknife(cls, best, runs, dt: float = 1.0):
    """Leave-one-run-out refits: {name: (estimate, standard error, min, max)}.

    Runs are the resampling unit because residuals inside a run are strongly correlated."""
    x0 = [getattr(best, n) for n in cls.names]
    th = np.array([[getattr(fit(cls, runs[:k] + runs[k + 1:], x0, dt)[0], n) for n in cls.names]
                   for k in range(len(runs))])
    n = len(runs)
    se = np.sqrt((n - 1) / n * np.sum((th - th.mean(0)) ** 2, axis=0))
    return {nm: {"estimate": x0[j], "se": float(se[j]), "t95": float(student_t.ppf(0.975, n - 1)),
                 "loo_min": float(th[:, j].min()),
                 "loo_max": float(th[:, j].max())} for j, nm in enumerate(cls.names)}


def to_json(one: OneState, two: TwoState, meta: dict) -> dict:
    return {"one_state": asdict(one), "two_state": asdict(two), "meta": meta}
