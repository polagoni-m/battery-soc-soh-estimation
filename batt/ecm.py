"""Thevenin equivalent-circuit models (1RC / 2RC) and HPPC parameter identification.

Model (I > 0 = discharge, SOC in 0..1, Q in Ah):
    SOC[k+1]  = SOC[k] - dt * I[k] / (3600 Q)
    v_j[k+1]  = a_j v_j[k] + R_j (1 - a_j) I[k],   a_j = exp(-dt / tau_j)     (exact ZOH)
    V[k]      = OCV(SOC[k], T) - R0 I[k] - sum_j v_j[k]
Parameters R0, R_j, tau_j are lookup tables over (temperature, SOC).
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import lfilter

from .ocv import OcvTable

PARAM_SOC_GRID = np.round(np.linspace(0.0, 1.0, 21), 3)


@dataclass
class EcmParams:
    n_rc: int
    temps: np.ndarray                     # (nT,)
    soc: np.ndarray                       # (nS,)
    r0: np.ndarray                        # (nT, nS) ohm
    r: np.ndarray                         # (n_rc, nT, nS) ohm
    tau: np.ndarray                       # (n_rc, nT, nS) s
    meta: dict = field(default_factory=dict)

    # ---- bilinear lookup with clamping
    def _w(self, soc, temp):
        soc = np.clip(np.asarray(soc, float), self.soc[0], self.soc[-1])
        T = np.clip(np.asarray(temp, float), self.temps[0], self.temps[-1])
        js = np.clip(np.searchsorted(self.soc, soc) - 1, 0, len(self.soc) - 2)
        jt = np.clip(np.searchsorted(self.temps, T) - 1, 0, len(self.temps) - 2)
        ws = (soc - self.soc[js]) / (self.soc[js + 1] - self.soc[js])
        wt = (T - self.temps[jt]) / (self.temps[jt + 1] - self.temps[jt])
        return js, jt, ws, wt

    @staticmethod
    def _bil(tab, js, jt, ws, wt):
        return ((1 - wt) * ((1 - ws) * tab[jt, js] + ws * tab[jt, js + 1])
                + wt * ((1 - ws) * tab[jt + 1, js] + ws * tab[jt + 1, js + 1]))

    def lookup(self, soc, temp):
        """Return (r0, r[n_rc], tau[n_rc]) at the given SOC / temperature (scalars or arrays)."""
        w = self._w(soc, temp)
        r0 = self._bil(self.r0, *w)
        r = np.array([self._bil(self.r[j], *w) for j in range(self.n_rc)])
        tau = np.array([self._bil(self.tau[j], *w) for j in range(self.n_rc)])
        return r0, r, tau

    def to_json(self) -> dict:
        return {"n_rc": self.n_rc, "temps": self.temps.tolist(), "soc": self.soc.tolist(),
                "r0": self.r0.tolist(), "r": self.r.tolist(), "tau": self.tau.tolist(),
                "meta": self.meta}

    @classmethod
    def from_json(cls, d: dict) -> "EcmParams":
        return cls(int(d["n_rc"]), np.array(d["temps"], float), np.array(d["soc"], float),
                   np.array(d["r0"], float), np.array(d["r"], float), np.array(d["tau"], float),
                   d.get("meta", {}))

    def save(self, path):
        with open(path, "w", newline="\n") as f:
            json.dump(self.to_json(), f, indent=1)
            f.write("\n")

    @classmethod
    def load(cls, path) -> "EcmParams":
        with open(path) as f:
            return cls.from_json(json.load(f))

    @classmethod
    def constant(cls, r0, r, tau, temps=(0.0, 50.0), soc=(0.0, 1.0)):
        """Convenience: SOC/temperature-independent parameters."""
        nT, nS = len(temps), len(soc)
        r = np.atleast_1d(np.asarray(r, float))
        tau = np.atleast_1d(np.asarray(tau, float))
        return cls(len(r), np.array(temps, float), np.array(soc, float), np.full((nT, nS), float(r0)),
                   np.broadcast_to(r[:, None, None], (len(r), nT, nS)).copy(),
                   np.broadcast_to(tau[:, None, None], (len(r), nT, nS)).copy())


def simulate(p: EcmParams, ocv: OcvTable, i, dt: float, temp, soc0: float, q_ah: float):
    """Open-loop simulation. i: (N,) current [A], temp: scalar or (N,) cell temperature.

    Returns (v_terminal, soc, v_rc) with soc[k] the SOC *at* sample k.
    """
    i = np.asarray(i, float)
    n = len(i)
    temp = np.broadcast_to(np.asarray(temp, float), (n,))
    soc = soc0 - np.concatenate([[0.0], np.cumsum(i[:-1])]) * dt / (3600.0 * q_ah)
    r0, r, tau = p.lookup(soc, temp)
    a = np.exp(-dt / tau)
    b = r * (1.0 - a)
    vrc = np.zeros((p.n_rc, n))
    for j in range(p.n_rc):
        x = 0.0
        aj, bj, vj = a[j], b[j], vrc[j]
        for k in range(n):
            vj[k] = x
            x = aj[k] * x + bj[k] * i[k]
    ocv_v = np.array([ocv(soc[k], temp[k]) for k in range(n)]) if np.ndim(temp) and np.ptp(temp) > 0 \
        else ocv(soc, float(temp[0]))
    v = ocv_v - r0 * i - vrc.sum(axis=0)
    return v, soc, vrc


def step_response(r0, r, tau, i_step, t):
    """Analytic terminal-voltage drop for a current step from rest (constant OCV):
    dV(t) = -I (R0 + sum R_j (1 - exp(-t/tau_j)))."""
    r = np.atleast_1d(r)
    tau = np.atleast_1d(tau)
    return -i_step * (r0 + sum(rj * (1 - np.exp(-t / tj)) for rj, tj in zip(r, tau)))


# ------------------------------------------------------------------- HPPC identification
@dataclass
class PulseWindow:
    t: np.ndarray
    i: np.ndarray
    v: np.ndarray
    soc: np.ndarray       # coulomb-counted SOC at each sample
    temp: float


def find_hppc_windows(t, i, v, ah, q_ah: float, temp: float, pre: float = 30.0):
    """Split an LG HG2 HPPC record into one window per SOC level.

    A level starts 'pre' s before each 1C (3 A, ~10 s) discharge pulse that follows a long
    rest and ends where the next slow 0.9 A SOC-step discharge starts (or at the record end).
    """
    soc = 1.0 + ah / q_ah
    dis = (i > 2.5) & (i < 3.5)
    starts = np.flatnonzero(dis & ~np.concatenate([[False], dis[:-1]]))
    step = (i > 0.6) & (i < 1.2)
    step_starts = np.flatnonzero(step & ~np.concatenate([[False], step[:-1]]))
    wins = []
    for s0 in starts:
        # require a rest of >= 20 min before the pulse (the SOC level's settling rest)
        # (pulses inside a level follow shorter rests; only the first pulse opens a window)
        prev = np.flatnonzero(np.abs(i[:s0]) > 0.05)
        if len(prev) and t[s0] - t[prev[-1]] < 1200:
            continue
        nxt = step_starts[step_starts > s0]
        e = nxt[0] - 1 if len(nxt) else len(t) - 1
        b = np.searchsorted(t, t[s0] - pre)
        sl = slice(b, e + 1)
        if t[e] - t[b] < 300:
            continue
        wins.append(PulseWindow(t[sl] - t[b], i[sl], v[sl], soc[sl], temp))
    return wins


def rest_offsets(windows, ocv: OcvTable):
    """Rested voltage before each window's first pulse minus the table OCV at that SOC.
    Returns (soc_points, offsets_V)."""
    sp, off = [], []
    for w in windows:
        j0 = np.flatnonzero(w.i > 2.5)[0]
        rest = w.t < 0.5 * w.t[j0]
        if np.any(rest):
            sp.append(float(np.mean(w.soc[rest])))
            off.append(float(np.mean(w.v[rest] - ocv(w.soc[rest], w.temp))))
    return np.array(sp), np.array(off)


def _grid(w: PulseWindow, h: float = 0.1):
    n = int(np.round(w.t[-1] / h)) + 1
    tg = np.arange(n) * h
    k = np.clip(np.searchsorted(w.t, tg + 1e-6, side="right") - 1, 0, len(w.t) - 1)
    ig = w.i[k]                                  # forward zero-order hold of logged current
    idx = np.clip(np.round(w.t / h).astype(int), 0, n - 1)
    return tg, ig, idx


def window_model(theta, n_rc, ig, idx, ocv_at_samples, h=0.1):
    r0 = theta[0]
    vrc = np.zeros_like(ig)
    for j in range(n_rc):
        rj, tj = theta[1 + 2 * j], theta[2 + 2 * j]
        a = np.exp(-h / tj)
        vrc += lfilter([0.0, rj * (1 - a)], [1.0, -a], ig)
    return ocv_at_samples - r0 * ig[idx] - vrc[idx]


def fit_window(w: PulseWindow, ocv: OcvTable, n_rc: int, h: float = 0.1, settle: float = 1.0):
    """Least-squares fit of R0, (R_j, tau_j) to one HPPC window. Returns (theta, rmse_V, offset)."""
    tg, ig, idx = _grid(w, h)
    ocv_s = ocv(w.soc, w.temp)
    # per-window OCV offset = measured rest voltage before the first pulse minus table OCV
    # (absorbs hysteresis / table error at this SOC level so R/tau are not biased by it)
    rest = w.t < 0.5 * (w.t[np.flatnonzero(w.i > 2.5)[0]])
    off = float(np.mean(w.v[rest] - ocv_s[rest])) if np.any(rest) else 0.0
    ocv_s = ocv_s + off
    j0 = np.flatnonzero(w.i > 2.5)[0]
    r0_init = max((w.v[j0 - 1] - w.v[j0]) / (w.i[j0] - w.i[j0 - 1]), 5e-3)
    if n_rc == 1:
        x0 = [r0_init, 0.01, 20.0]
        lb, ub = [1e-4, 1e-5, 0.5], [0.3, 0.3, 600.0]
    else:
        x0 = [r0_init, 0.008, 5.0, 0.01, 200.0]
        lb, ub = [1e-4, 1e-5, 0.5, 1e-5, 40.0], [0.3, 0.3, 40.0, 0.3, 4000.0]
    x0 = np.clip(x0, np.array(lb) * 1.01, np.array(ub) * 0.99)

    # ignore samples within `settle` s after a current step: the logger catches the step
    # mid-transition and the sub-second response is folded into R0 for a 1 Hz model
    steps = w.t[np.flatnonzero(np.abs(np.diff(w.i)) > 0.2) + 1]
    k = np.searchsorted(steps, w.t, side="right") - 1
    since = np.where(k >= 0, w.t - steps[np.clip(k, 0, None)], np.inf)
    use = since >= settle

    def res(lx):
        return (window_model(np.exp(lx), n_rc, ig, idx, ocv_s, h) - w.v)[use]

    sol = least_squares(res, np.log(x0), bounds=(np.log(lb), np.log(ub)), x_scale="jac",
                        max_nfev=400)
    theta = np.exp(sol.x)
    rmse = float(np.sqrt(np.mean(sol.fun ** 2)))
    return theta, rmse, off


def identify(hppc_by_temp: dict, ocv: OcvTable, n_rc: int):
    """Fit every HPPC window at every temperature; build (T x SOC) lookup tables.

    hppc_by_temp: {temp_c: list[PulseWindow]}.
    Returns (EcmParams, list of per-window records).
    """
    temps = np.array(sorted(hppc_by_temp), float)
    nS = len(PARAM_SOC_GRID)
    r0 = np.zeros((len(temps), nS))
    r = np.zeros((n_rc, len(temps), nS))
    tau = np.zeros((n_rc, len(temps), nS))
    records = []
    for a, T in enumerate(temps):
        pts = []
        for w in hppc_by_temp[T]:
            theta, rmse, off = fit_window(w, ocv, n_rc)
            s = float(np.mean(w.soc))
            pts.append((s, theta))
            records.append({"temp_c": float(T), "soc": round(s, 4), "rmse_mv": round(1e3 * rmse, 3),
                            "ocv_offset_mv": round(1e3 * off, 2), "r0_mohm": round(1e3 * theta[0], 3),
                            **{f"r{j + 1}_mohm": round(1e3 * theta[1 + 2 * j], 3) for j in range(n_rc)},
                            **{f"tau{j + 1}_s": round(theta[2 + 2 * j], 3) for j in range(n_rc)}})
        pts.sort(key=lambda p: p[0])
        s = np.array([p[0] for p in pts])
        th = np.array([p[1] for p in pts])
        # log-interpolate onto the common SOC grid (clamped beyond the measured range)
        r0[a] = np.exp(np.interp(PARAM_SOC_GRID, s, np.log(th[:, 0])))
        for j in range(n_rc):
            r[j, a] = np.exp(np.interp(PARAM_SOC_GRID, s, np.log(th[:, 1 + 2 * j])))
            tau[j, a] = np.exp(np.interp(PARAM_SOC_GRID, s, np.log(th[:, 2 + 2 * j])))
    p = EcmParams(n_rc, temps, PARAM_SOC_GRID.astype(float), r0, r, tau,
                  meta={"source": "LG HG2 HPPC (Kollmeyer et al., Mendeley Data, CC BY 4.0)"})
    return p, records


def rmse(a, b) -> float:
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


# ------------------------------------------------------- drive-cycle refinement (stage 2)
REFINE_KNOTS = np.array([0.05, 0.25, 0.5, 0.75, 0.95])


def _row_params(p: EcmParams, j: int) -> EcmParams:
    """Single-temperature copy of row j (duplicated so the bilinear lookup still works)."""
    return EcmParams(p.n_rc, np.array([p.temps[j], p.temps[j] + 1.0]), p.soc,
                     np.repeat(p.r0[[j]], 2, 0), np.repeat(p.r[:, [j]], 2, 1),
                     np.repeat(p.tau[:, [j]], 2, 1))


def _apply_scales(base: EcmParams, x: np.ndarray) -> EcmParams:
    """x = log-scales: [R0 knots, R_j knots..., log tau_j global...]."""
    nk = len(REFINE_KNOTS)
    q = EcmParams(base.n_rc, base.temps, base.soc, base.r0.copy(), base.r.copy(), base.tau.copy())
    q.r0 *= np.exp(np.interp(base.soc, REFINE_KNOTS, x[:nk]))[None, :]
    for j in range(base.n_rc):
        q.r[j] *= np.exp(np.interp(base.soc, REFINE_KNOTS, x[nk * (j + 1):nk * (j + 2)]))[None, :]
        q.tau[j] *= np.exp(x[nk * (base.n_rc + 1) + j])
    return q


def refine_on_cycles(p: EcmParams, ocv: OcvTable, train: dict, reg: float = 0.005):
    """Stage-2 identification: rescale the HPPC tables of each temperature so that the
    1 Hz simulation matches the *training* drive cycles at that temperature.

    train: {temp: list of (i, v, temp_series, soc0, q_ah)} at 1 Hz.
    A small ridge penalty (reg [V per unit log-scale]) keeps the result close to the HPPC fit.
    Returns (refined EcmParams, {temp: training RMSE before/after}).
    """
    out = EcmParams(p.n_rc, p.temps, p.soc, p.r0.copy(), p.r.copy(), p.tau.copy(), dict(p.meta))
    info = {}
    nk = len(REFINE_KNOTS)
    nx = nk * (p.n_rc + 1) + p.n_rc
    for j, T in enumerate(p.temps):
        if float(T) not in train:
            continue
        base = _row_params(p, j)
        cyc = train[float(T)]

        def res(x):
            q = _apply_scales(base, x)
            r = [simulate(q, ocv, i, 1.0, float(T), s0, qa)[0] - v for (i, v, _, s0, qa) in cyc]
            return np.concatenate(r + [reg * x * np.sqrt(sum(len(c[0]) for c in cyc))])

        r_before = res(np.zeros(nx))[:-nx]
        sol = least_squares(res, np.zeros(nx), bounds=(-2.5, 2.5), max_nfev=200, diff_step=1e-3)
        q = _apply_scales(base, sol.x)
        out.r0[j], out.r[:, j], out.tau[:, j] = q.r0[0], q.r[:, 0], q.tau[:, 0]
        info[float(T)] = {"train_rmse_mv_before": round(1e3 * float(np.sqrt(np.mean(r_before ** 2))), 2),
                          "train_rmse_mv_after": round(1e3 * float(np.sqrt(np.mean(sol.fun[:-nx] ** 2))), 2),
                          "log_scales": np.round(sol.x, 4).tolist()}
    out.meta["refined_on"] = "Mixed1+Mixed2 drive cycles (training set)"
    return out, info
