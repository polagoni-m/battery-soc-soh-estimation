"""Electrochemical constraint on charging: anode potential against charge rate and SOC.

PyBaMM Doyle-Fuller-Newman (DFN) model with the published Chen2020 parameters (LG M50 21700,
5 Ah, graphite-SiOx / NMC811): a DIFFERENT cell from the HG2, not fitted to it. Every run is
isothermal at 25 degC: the parameter set gives no temperature dependence to build on.

Criterion: lithium plating becomes possible when the negative electrode potential at the separator
(solid minus electrolyte potential, i.e. against Li/Li+) falls below 0 V.

1. Constant-current charges from 0 % SOC -> SOC at which each rate reaches 0 V -> first
   estimate of the highest C-rate at each SOC. Charging along that estimate polarises the electrode
   more than a constant current does, so it is then lowered iteratively until charges that follow
   it from 0, 20, 40 and 60 % SOC stay at least MARGIN above 0 V (the charge-rate curve that
   batt.limits uses).
2. Mesh refinement and SPMe-versus-DFN comparison near the threshold.
3. 10 s pulses from rest: how much more the electrode accepts when it is not already polarised.
4. Checks of the curve: a start SOC not used in the iteration (80 %), a finer current profile and
   a finer mesh.

SOC and C-rate refer to the capacity that the parameter set holds between its voltage limits
(5.15 Ah), not to the nominal 5 Ah. Runs are ended by SOC: the 4.2 V cut-off of the parameter set is
raised so that the anode potential can be followed further, and the SOC at which 4.2 V is reached is
reported.

Writes results/plating/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt.limits import charge_rate_cap  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "plating"
RATES = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0)
V_STOCK = 4.2                        # upper cut-off of the parameter set [V]
MARGIN = 0.005                       # anode potential kept in hand by the curve [V]
GRID = np.round(np.linspace(0, 1, 21), 3)
PHI = "Negative electrode surface potential difference at separator interface [V]"


def usable_capacity():
    """Capacity between 0 and 100 % SOC of the parameter set [Ah], from its stoichiometry limits."""
    import pybamm
    pv, par = pybamm.ParameterValues("Chen2020"), pybamm.LithiumIonParameters()
    x0, x100 = pybamm.lithium_ion.get_min_max_stoichiometries(pv, par)[:2]
    return float(pv.evaluate(par.n.Q_init) * (x100 - x0))


def solve(soc0, t, c_rate, refine=1, model="DFN"):
    """Charge at c_rate (scalar or one value per time in t). Returns (soc, anode potential, V)."""
    import pybamm
    pv = pybamm.ParameterValues("Chen2020")
    q = usable_capacity()
    pv["Upper voltage cut-off [V]"] = 4.6       # the run is ended by SOC, not by voltage
    cr = np.broadcast_to(np.asarray(c_rate, float), t.shape)
    pv["Current function [A]"] = pybamm.Interpolant(t, -q * cr, pybamm.t)
    m = getattr(pybamm.lithium_ion, model)()
    pts = {k: v * refine for k, v in m.default_var_pts.items()}
    sim = pybamm.Simulation(m, parameter_values=pv, var_pts=pts, solver=pybamm.IDAKLUSolver(rtol=1e-7, atol=1e-9))
    sol = sim.solve([t[0], t[-1]], t_interp=t, initial_soc=float(soc0))
    ts = np.asarray(sol["Time [s]"].entries)
    ah = np.concatenate([[0.0], np.cumsum(0.5 * (cr[1:] + cr[:-1]) * np.diff(t))]) / 3600.0
    return soc0 + np.interp(ts, t, ah), np.asarray(sol[PHI].entries), np.asarray(sol["Voltage [V]"].entries)


def cc(rate, soc_end=0.99, **kw):
    return solve(0.0, np.linspace(0, soc_end * 3600 / rate, 400), rate, **kw)


def crossing(soc, phi):
    """First SOC at which the anode potential reaches 0 V (None if it stays above)."""
    k = np.flatnonzero(phi <= 0.0)
    if not len(k):
        return None
    k = k[0]
    if k == 0:
        return 0.0
    w = phi[k - 1] / (phi[k - 1] - phi[k])
    return float(soc[k - 1] + w * (soc[k] - soc[k - 1]))


def pulse_rate(soc, dur=10.0, top=8.0):
    """Highest C-rate of a charge pulse from rest that keeps the anode above 0 V (up to top)."""
    lo, hi, t = 0.0, top, np.linspace(0, dur, 21)
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        try:
            ok = np.min(solve(soc, t, mid)[1]) > 0.0
        except Exception:               # solver failure at an extreme rate counts as not allowed
            ok = False
        lo, hi = (mid, hi) if ok else (lo, mid)
    return lo


def follow(curve, soc0=0.0, soc_end=0.8, dt=10.0, **kw):
    soc, ts, cs = soc0, [0.0], []
    while soc < soc_end:
        cs.append(charge_rate_cap(curve, soc))
        soc += cs[-1] * dt / 3600.0
        ts.append(ts[-1] + dt)
    cs.append(charge_rate_cap(curve, soc))
    t = np.array(ts)
    return (t, *solve(soc0, t, np.array(cs), **kw))


def self_consistent(curve, aim=MARGIN + 0.0005, gain=5.0, n_max=80):
    """Lower the knots until charges along the curve from four start SOC keep the anode above MARGIN
    (the update aims at `aim` volts). Each knot reacts to the lowest potential between its two neighbours, and is only
    ever lowered, so the result errs towards less current. gain is in C per volt."""
    c = np.array(curve)
    for n in range(n_max):
        e = np.full(len(GRID), aim)
        for s0 in (0.0, 0.2, 0.4, 0.6):
            _, soc, phi, _ = follow(tuple(c), soc0=s0, soc_end=0.985)
            for j, g in enumerate(GRID):
                m = np.abs(soc - g) <= 0.05
                if m.any():
                    e[j] = min(e[j], phi[m].min())
        if e.min() > MARGIN:
            break
        c = np.minimum.accumulate(c + gain * np.minimum(e - aim, 0.0))
    return np.floor(1e4 * c) / 1e4, n


def at_voltage(soc, phi, v, limit=V_STOCK):
    """(SOC at which the terminal voltage reaches limit, lowest anode potential up to there)."""
    k = np.flatnonzero(v >= limit)
    if not len(k):
        return None, float(phi.min())
    k = max(int(k[0]), 1)
    w = (limit - v[k - 1]) / (v[k] - v[k - 1])
    s, p = soc[k - 1] + w * (soc[k] - soc[k - 1]), phi[k - 1] + w * (phi[k] - phi[k - 1])
    return float(s), float(min(phi[:k].min(), p))


def mv(x):
    return round(1e3 * float(x), 1)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = {r: cc(r) for r in RATES}
    cross = {r: crossing(x[0], x[1]) for r, x in runs.items()}
    pts = sorted((s, r) for r, s in cross.items() if s is not None)
    never = [r for r, s in cross.items() if s is None]          # rates that stay above 0 V to 99 % SOC
    s, r = [p[0] for p in pts], [p[1] for p in pts]
    if never:
        s, r = s + [1.0], r + [max(never)]
    first = np.round(np.minimum.accumulate(np.interp(GRID, s, r)), 4)
    curve, n_it = self_consistent(first)

    checks, g = {}, np.linspace(0.05, 0.95, 91)
    for x in (0.7, 1.0, 1.5):
        c = {"DFN": {"crossing_soc": round(cross[x], 4) if cross[x] is not None else None}}
        for name, kw in (("DFN_mesh_x2", {"refine": 2}), ("DFN_mesh_x3", {"refine": 3}), ("SPMe", {"model": "SPMe"})):
            sc, ph, _ = cc(x, **kw)
            z = crossing(sc, ph)
            c[name] = {"crossing_soc": round(z, 4) if z is not None else None,
                       "max_potential_change_mv": round(1e3 * float(np.max(np.abs(
                           np.interp(g, sc, ph) - np.interp(g, runs[x][0], runs[x][1])))), 2)}
        checks[f"{x:g}C"] = c
    pulse = {f"{x:g}": round(pulse_rate(x), 2) for x in (0.2, 0.4, 0.6, 0.8)}
    p_first = follow(tuple(first))[2]
    tf, sf, pf, _ = follow(tuple(curve))
    starts = {}
    for name, kw in (("10s_profile", {}), ("2s_profile", {"dt": 2.0}), ("10s_profile_mesh_x2", {"refine": 2})):
        f = {x: follow(tuple(curve), soc0=x, soc_end=0.95, **kw) for x in (0.0, 0.2, 0.4, 0.6, 0.8)}
        starts[name] = {f"{x:g}": mv(y[2].min()) for x, y in f.items()}
        if name == "10s_profile":
            v_stock = {f"{x:g}": round(at_voltage(*y[1:])[0], 3) for x, y in f.items()}
    comp = {"following_constant_current_estimate": {"min_anode_potential_mv": mv(p_first.min())},
            "following_curve": {"minutes": round(float(tf[-1]) / 60, 1), "min_anode_potential_mv": mv(pf.min())}}
    for x in sorted({max(never) if never else RATES[0], 1.0, 1.5}):
        soc, phi, _ = runs[x]
        sv, pv = at_voltage(*runs[x])
        comp[f"constant_{x:g}C"] = {"minutes": round(0.8 * 60 / x, 1), "min_anode_potential_mv": mv(phi[soc <= 0.8].min()),
                                    "with_4p2V_cutoff": {"end_soc": round(sv, 3), "minutes": round(60 * sv / x, 1),
                                                         "min_anode_potential_mv": mv(pv)}}
    summ = {"parameter_set": "Chen2020 (LG M50 21700, 5 Ah), isothermal 25 degC; not the HG2",
            "usable_capacity_ah": round(usable_capacity(), 4), "nominal_capacity_ah": 5.0, "margin_mv": 1e3 * MARGIN,
            "voltage_note": "runs ended by SOC with the upper cut-off raised to 4.6 V unless stated",
            "soc_at_4p2V_following_curve_from_soc": v_stock,
            "criterion": "negative electrode potential at the separator vs Li/Li+ > 0 V",
            "soc_at_zero_anode_potential": {f"{k:g}C": (round(v, 3) if v is not None else None) for k, v in cross.items()},
            "charge_rate_curve": {"soc": GRID.tolist(), "c_rate": curve.tolist(),
                                  "constant_current_estimate": first.tolist(), "iterations": n_it},
            "min_anode_potential_mv_following_curve_from_soc": starts,
            "mesh_and_model_check": checks, "pulse_10s_from_rest_c_rate": pulse, "charge_0_to_80pct": comp}
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(summ, f, indent=1)
        f.write("\n")

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for k, x in enumerate((0.3, 0.5, 0.7, 1.0, 1.5, 2.0)):
        ax[0].plot(100 * runs[x][0], 1e3 * runs[x][1], color=plt.cm.viridis(k / 6), lw=1.2, label=f"{x:g}C")
    ax[0].plot(100 * sf, 1e3 * pf, "r--", lw=1, label="following the curve")
    ax[0].axhline(0, color="k", lw=1)
    ax[0].set(xlabel="SOC [%]", ylabel="anode potential vs Li [mV]", ylim=(-120, 250),
              title="Constant-current charge (DFN, Chen2020, 25 °C)")
    ax[0].legend(fontsize=7)
    ax[1].plot(100 * GRID, first, "0.6", label="constant-current estimate")
    ax[1].plot(100 * GRID, curve, "r", label="self-consistent curve (used as the limit)")
    ax[1].plot([100 * float(k) for k in pulse], list(pulse.values()), "ks", ms=4, label="10 s pulse from rest")
    ax[1].set(xlabel="SOC [%]", ylabel="C-rate", title="Highest rate with the anode above 0 V")
    ax[1].legend(fontsize=7)
    save(fig, OUT / "anode_potential.png")
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
