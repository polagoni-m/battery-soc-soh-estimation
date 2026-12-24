"""Predictive charge / discharge limits (2, 10, 30 s): ageing scaling, verification on the
simulated plant, comparison with measured LG HG2 pulses, and a closed-loop scenario.

1. Resistance growth against capacity fade from the Oxford 1C and pseudo-OCV checks
   (Kokam 740 mAh pouch cells: a different cell and chemistry from the HG2).
2. Grid check: at every limit a plant with a 0.1 s step stays inside the envelope; 2 % above the
   limit it does not.
3. Measured HPPC pulses: end-of-pulse voltage, and whether the predicted 10 s limit separates the
   pulses the tester completed from those it cut or current-limited at 2.8 V / 4.2 V.
4. Held-out drive cycles: voltage prediction 2, 10 and 30 s ahead from the EKF state.
5. Closed loop: an aged cell under a demanding load, with and without the limiter.

Writes results/limits/ and results/soh/resistance_growth.csv (Oxford-derived, ODbL).
"""
from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from batt import bms, data, ecm, estimators as est, limits as lim, thermal as thm  # noqa: E402
from batt.pack import PackConfig  # noqa: E402
from batt.plotting import plt, save  # noqa: E402
from run_thermal import TEST, load_model, rms, write_csv  # noqa: E402

OUT = ROOT / "results" / "limits"
HORIZONS = (2, 10, 30)
GRID = {"soc": (0.0, 0.02, 0.04, 0.05, 0.06, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.97), "temp": (0, 5, 10, 25, 40, 50, 53),
        "soh": (1.0, 0.9, 0.8), "history": ("rested", "after_120s_discharge", "after_120s_charge")}
ANOMALOUS = {(2, 7400), (5, 5000)}      # abrupt drops reported in run_soh.py


def limit_config(**kw):
    """Limiter settings: temperature margin from the thermal model's TRAINING error, charge-rate
    curve from the electrochemical model (run_plating.py; another cell, 25 degC parameters)."""
    u = json.loads((ROOT / "results/thermal/summary.json").read_text())["under_prediction"]["train"]
    c = json.loads((ROOT / "results/plating/summary.json").read_text())["charge_rate_curve"]["c_rate"]
    return lim.LimitConfig(**{"t_margin": math.ceil(10 * u["max_measured_minus_model_c"]) / 10, "chg_c_rate": tuple(c), **kw})


def hotter(th, ratio):
    """A plant that heats up `ratio` times more than the model for the same current (same time constant)."""
    return thm.OneState(th.c / ratio, th.r * ratio)


def setup():
    p, tab = load_model()
    th = thm.load_params(ROOT / "results/thermal/thermal_params.json")["one_state"]
    return p, tab, est.FastTables(p, tab), th


# ------------------------------------------------------------------ 1. ageing
def oxford_growth():
    rows = []
    for cell, cyc in data.load_oxford().items():
        first = None
        for n, d in cyc.items():
            if not {"C1dc", "OCVdc"} <= set(d) or len(d["C1dc"]["q"]) < 100 or len(d["OCVdc"]["q"]) < 100:
                continue
            q1, q0 = (np.abs(d[k]["q"] - d[k]["q"][0]) for k in ("C1dc", "OCVdc"))
            x = np.linspace(0.3, 0.6, 16) * q1[-1]
            dt_h = (d["C1dc"]["t"][-1] - d["C1dc"]["t"][0]) * 24.0
            i1 = 1e-3 * q1[-1] / dt_h
            r = float(np.mean(np.interp(x, q0, d["OCVdc"]["v"]) - np.interp(x, q1, d["C1dc"]["v"])) / i1)
            first = first or (q1[-1], r)
            rows.append({"cell": cell, "cycle": n, "soh": round(float(q1[-1] / first[0]), 5),
                         "r_apparent_mohm": round(1e3 * r, 3), "r_ratio": round(r / first[1], 4),
                         "used_in_fit": int((cell, n) not in ANOMALOUS)})
    write_csv(ROOT / "results/soh/resistance_growth.csv", rows)
    use = [r for r in rows if r["used_in_fit"]]

    def slope(rr):
        x = np.array([1 - r["soh"] for r in rr])
        return float(x @ np.array([r["r_ratio"] - 1 for r in rr]) / (x @ x))
    k = slope(use)
    cells = sorted({r["cell"] for r in use})
    loco = []
    for c in cells:
        kc = slope([r for r in use if r["cell"] != c])
        loco += [abs(1 + kc * (1 - r["soh"]) - r["r_ratio"]) for r in use if r["cell"] == c]
    return round(k, 2), {"growth_per_unit_fade": round(k, 2), "n_checkpoints": len(use), "n_cells": len(cells),
                         "per_cell": {str(c): round(slope([r for r in use if r["cell"] == c]), 2) for c in cells},
                         "leave_one_cell_out_mae_of_ratio": round(float(np.mean(loco)), 3),
                         "mean_underestimate_above_20pct_fade": round(float(np.mean(
                             [r["r_ratio"] - 1 - round(k, 2) * (1 - r["soh"]) for r in use if r["soh"] < 0.8])), 3),
                         "max_fade_in_fit": round(max(1 - r["soh"] for r in use), 3),
                         "scale_at_soh_0p8": round(1 + round(k, 2) * 0.2, 3)}, use


# ------------------------------------------------------------------ 2. grid verification
def pre_state(p, tab, ft, th, hist, soc, temp, q, rs):
    if hist == "rested":
        return lim.CellState(soc, 0.0, 0.0, temp, temp)
    i = 2.0 if "discharge" in hist else -1.0
    c = thm.CoupledCell(p, tab, th, q, soc + 120 * i / 3600 / q, temp, r_scale=rs, tab=ft)
    for _ in range(120):
        c.step(i)
    return lim.CellState(c.soc, c.v[0], c.v[1], c.temp, temp)


def plant_check(p, tab, ft, th, cfg, x, i, h, q, rs, dt=0.1):
    """Worst excess of each constraint on a fine-step plant held at current i for h seconds."""
    c = thm.CoupledCell(p, tab, th, q, x.soc, x.t_amb, t0=x.temp, dt=dt, r_scale=rs, tab=ft)
    c.v = [x.v1, x.v2]
    ev = es = et = ec = -1e9
    for k in range(int(round(h / dt)) + 1):
        v = c.terminal(i)
        ev = max(ev, (v - cfg.v_max) if i < 0 else (cfg.v_min - v))
        es = max(es, (c.soc - cfg.soc_max) if i < 0 else (cfg.soc_min - c.soc))
        et = max(et, c.temp - (cfg.t_max - cfg.t_margin))
        if i < 0 and cfg.chg_c_rate:
            ec = max(ec, -i - q * lim.charge_rate_cap(cfg.chg_c_rate, c.soc))
        c.step(i)
    return ev, es, et, ec


def scan_limit(p, tab, ft, th, cfg, x, h, charge, q, rs, n=200):
    """Limit by brute force, independent of batt.limits: step CoupledCell for n + 1 currents from
    zero to the rating and test the envelope written out here. Returns (largest current for which it
    and every smaller one is allowed, next current)."""
    temp_ramp = np.interp(x.temp, [cfg.t_derate_start, cfg.t_max], [1, 0])
    top = (cfg.i_max_chg * np.interp(x.temp, [cfg.t_chg_zero, cfg.t_chg_full], [0, 1]) if charge else cfg.i_max_dis) * temp_ramp
    last = 0.0
    for cur in np.linspace(0, top, n + 1):
        c = thm.CoupledCell(p, tab, th, q, x.soc, x.t_amb, t0=x.temp, dt=cfg.dt, r_scale=rs, tab=ft)
        c.v = [x.v1, x.v2]
        i = -cur if charge else cur
        for k in range(int(round(h / cfg.dt)) + 1):
            v = c.terminal(i)
            if charge:
                bad = v > cfg.v_max or c.soc > cfg.soc_max or cur > q * np.interp(c.soc, np.linspace(0, 1, len(cfg.chg_c_rate)), cfg.chg_c_rate)
            else:
                bad = v < cfg.v_min or c.soc < cfg.soc_min
            if bad or c.temp > cfg.t_max - cfg.t_margin:
                return last, float(cur)
            c.step(i)
        last = float(cur)
    return last, float("inf")


def scan_job(arg):
    """Compare the limiter with the brute-force scan over a coarser grid that includes 0-5 % and 100 % SOC."""
    growth, soh = arg
    p, tab, ft, th = setup()
    cfg = limit_config()
    out = []
    for T in (5.0, 25.0, 45.0, 52.0):
        q, rs = tab.capacity(T) * soh, lim.resistance_scale(soh, growth)
        L = lim.Limiter(ft, th, cfg, q, rs)
        for soc in (0.0, 0.02, 0.045, 0.051, 0.1, 0.3, 0.6, 0.9, 1.0):
            for v1, v2 in ((0.0, 0.0), (0.02, 0.04), (-0.02, -0.03)):
                x = lim.CellState(soc, v1, v2, T, min(T, 40.0))
                for h in (2, 30):
                    for chg in (False, True):
                        i = L.limit(x, h, chg)[0]
                        lo, hi = scan_limit(p, tab, ft, th, cfg, x, h, chg, q, rs)
                        out.append((i, lo, hi, bool(lo - 1e-5 <= i <= hi + 1e-5)))
    return out


def grid_job(arg):
    growth, soh, temp = arg
    p, tab, ft, th = setup()
    cfg = limit_config()
    q = tab.capacity(temp) * soh
    rs = lim.resistance_scale(soh, growth)
    aged = lim.Limiter(ft, th, cfg, q, rs)
    fresh = lim.Limiter(ft, th, cfg, tab.capacity(temp), 1.0)
    rows = []
    for soc in GRID["soc"]:
        for hist in GRID["history"]:
            x = pre_state(p, tab, ft, th, hist, soc, float(temp), q, rs)
            for h in HORIZONS:
                for chg in (False, True):
                    sg = -1.0 if chg else 1.0
                    cap = lim.rating(cfg, x.temp, chg)
                    i, pw, why = aged.limit(x, h, chg)
                    at = plant_check(p, tab, ft, th, cfg, x, sg * i, h, q, rs)
                    up = 1.02 * i + 0.01
                    ab = plant_check(p, tab, ft, th, cfg, x, sg * up, h, q, rs)
                    row = {"soh": soh, "temp_c": temp, "soc": soc, "history": hist, "horizon_s": h,
                           "direction": "charge" if chg else "discharge", "limit_a": round(i, 4), "power_w": round(pw, 3),
                           "binding": lim.CONSTRAINT_NAMES[why],
                           "excess_v_mv": round(1e3 * at[0], 3), "excess_soc_pct": round(100 * at[1], 4),
                           "excess_t_mk": round(1e3 * at[2], 3), "excess_charge_rate_ma": round(1e3 * at[3], 3) if chg else "",
                           "violated_2pct_above": int(max(ab) > 0.0) if why != lim.RATING else int(up > cap),
                           "closed_form_a": round(aged.closed_form(x, h, chg), 4)}
                    for nm, j in (("closed_form", row["closed_form_a"]), ("fresh_cell", fresh.limit(x, h, chg)[0])):
                        e = plant_check(p, tab, ft, th, cfg, x, sg * j, h, q, rs)
                        row[f"excess_v_mv_{nm}"] = round(1e3 * e[0], 2)
                    rows.append(row)
    return rows


def long_horizon(p, tab, ft, th, growth, plants, h=300.0):
    """Discharge limits held for 300 s (about one thermal time constant), where heating matters."""
    cfg = limit_config()
    rows = []
    for soh in (1.0, 0.8):
        for T in (25, 40, 45, 50):
            for soc in (0.7, 0.8, 0.9):
                q, rs = tab.capacity(T) * soh, lim.resistance_scale(soh, growth)
                x = lim.CellState(soc, temp=float(T), t_amb=float(T))
                i, pw, why = lim.Limiter(ft, th, cfg, q, rs).limit(x, h)
                at = plant_check(p, tab, ft, th, cfg, x, i, h, q, rs)
                ab = plant_check(p, tab, ft, th, cfg, x, 1.02 * i, h, q, rs)
                rows.append({"soh": soh, "temp_c": T, "soc": soc, "limit_a": round(i, 3), "power_w": round(pw, 2),
                             "binding": lim.CONSTRAINT_NAMES[why], "excess_v_mv": round(1e3 * at[0], 3),
                             "excess_t_mk": round(1e3 * at[2], 3), "excess_v_mv_2pct_above": round(1e3 * ab[0], 2),
                             "excess_t_mk_2pct_above": round(1e3 * ab[2], 2),
                             "end_temp_c": round(cfg.t_max - cfg.t_margin + at[2], 3),
                             **{f"above_t_max_c_{n}": round(plant_check(p, tab, ft, t, cfg, x, i, h, q, rs)[2] - cfg.t_margin, 3)
                                for n, t in plants.items()}})
    return rows


# ------------------------------------------------------------------ 3. measured pulses
def measured_pulses(p, tab, ft, th):
    """Predict each measured ~10 s HPPC pulse from the state just before it."""
    free = lim.LimitConfig(i_max_dis=60.0, i_max_chg=60.0, t_derate_start=1e3, t_max=2e3, t_chg_zero=-1e3,
                           t_chg_full=-999.0, soc_min=-1.0, soc_max=2.0)
    rows = []
    for T in data.LG_TEMPS:
        raw = data.load_lg("HPPC", T)
        s = data.resample_1hz(raw)
        q = tab.capacity(T)
        # RC state along the record: logged current and temperature, open loop
        soc = 1.0 + s.ah / q
        r0, r, tau = p.lookup(np.clip(soc, 0, 1), s.temp)
        a = np.exp(-1.0 / tau)
        vrc = np.zeros((2, len(s.t)))
        for k in range(len(s.t) - 1):
            vrc[:, k + 1] = a[:, k] * vrc[:, k] + r[:, k] * (1 - a[:, k]) * s.i[k]
        on = np.abs(raw.i) > 1.3
        e = np.flatnonzero(np.diff(on.astype(int)))
        for b, c in zip(e[0::2] + 1, e[1::2] + 1):
            dur = float(raw.t[c - 1] - raw.t[b])
            if dur > 11.0 or abs(raw.temp[b] - raw.temp[0]) > 2.0 or raw.t[b] < 2.0:
                continue
            i, v = raw.i[b:c], raw.v[b:c]
            chg = i[0] < 0
            peak = float(np.max(np.abs(i)))
            hit = bool(v.max() >= 4.1995 if chg else v.min() <= 2.8005)
            if not hit and dur < 9.5:
                continue
            k = int(raw.t[b]) - 1
            x = lim.CellState(float(1 + raw.ah[b - 1] / q), float(vrc[0, k]), float(vrc[1, k]), float(raw.temp[b - 1]),
                              float(raw.temp[0]))
            L = lim.Limiter(ft, th, free, q)
            i10 = L.limit(x, 10.0, chg)[0]
            row = {"temp_c": T, "soc": round(x.soc, 3), "direction": "charge" if chg else "discharge",
                   "peak_current_a": round(peak, 2), "duration_s": round(dur, 1), "reached_voltage_limit": int(hit),
                   "predicted_10s_limit_a": round(i10, 2), "limit_agrees": int((i10 < peak) == hit)}
            row.update({"v_end_meas": "", "v_end_model": "", "current_for_measured_voltage_a": ""})
            if not hit and np.ptp(i[3:]) < 0.2:
                n = len(i)
                im = float(np.mean(i))
                cell = thm.CoupledCell(p, tab, th, q, x.soc, x.t_amb, t0=x.temp, dt=dur / 10.0, tab=ft)
                cell.v = [x.v1, x.v2]
                for _ in range(10):
                    cell.step(im)
                vm = float(np.mean(v[n - 3:]))
                cf = replace(free, v_min=vm) if not chg else replace(free, v_max=vm)
                row.update(v_end_meas=round(vm, 4), v_end_model=round(cell.terminal(im), 4),
                           current_for_measured_voltage_a=round(lim.Limiter(ft, th, cf, q).limit(x, 10.0, chg)[0], 3))
            rows.append(row)
    return rows


def pulse_summary(rows):
    out = {}
    for d in ("discharge", "charge"):
        rr = [r for r in rows if r["direction"] == d]
        ok, ht = [r for r in rr if not r["reached_voltage_limit"]], [r for r in rr if r["reached_voltage_limit"]]
        vv = [r for r in rr if r["v_end_meas"] != ""]
        ev = np.array([1e3 * (r["v_end_model"] - r["v_end_meas"]) for r in vv])
        ei = np.array([100 * (r["current_for_measured_voltage_a"] / r["peak_current_a"] - 1) for r in vv if r["peak_current_a"] > 5])
        by = {str(T): round(rms([e for e, r in zip(ev, vv) if r["temp_c"] == T]), 1) for T in data.LG_TEMPS}
        out[d] = {"completed_pulses": len(ok), "completed_and_allowed": sum(r["limit_agrees"] for r in ok),
                  "voltage_limited_pulses": len(ht), "voltage_limited_and_refused": sum(r["limit_agrees"] for r in ht),
                  "end_voltage_rmse_mv": round(rms(ev), 1), "end_voltage_bias_mv": round(float(ev.mean()), 1),
                  "end_voltage_rmse_mv_by_temp": by, "end_voltage_max_abs_mv": round(float(np.abs(ev).max()), 1),
                  "current_error_pct_median_abs": round(float(np.median(np.abs(ei))), 1),
                  "current_error_pct_p95_abs": round(float(np.percentile(np.abs(ei), 95)), 1),
                  "current_error_pulses_above_5a": len(ei)}
    out["voltage_limited_but_allowed"] = [
        {k: r[k] for k in ("temp_c", "soc", "direction", "peak_current_a", "duration_s", "predicted_10s_limit_a")}
        for r in rows if r["reached_voltage_limit"] and not r["limit_agrees"]]
    return out


def charge_map(tab, ft, th, growth):
    """Which constraint sets the charge limit along SOC at 25 degC, and what the charge-rate curve costs."""
    out = {"binding_soc_ranges": {}, "limit_10s_a": {}}
    soc = [k / 100 for k in range(1, 100)]
    for soh in (1.0, 0.8):
        q, rs = tab.capacity(25) * soh, lim.resistance_scale(soh, growth)
        L, L0 = (lim.Limiter(ft, th, c, q, rs) for c in (limit_config(), limit_config(chg_c_rate=())))
        for h in HORIZONS:
            seg = []
            for s in soc:
                w = lim.CONSTRAINT_NAMES[L.limit(lim.CellState(s), h, True)[2]]
                if seg and seg[-1][0] == w:
                    seg[-1][2] = s
                else:
                    seg.append([w, s, s])
            out["binding_soc_ranges"][f"soh{soh:g}_{h}s"] = seg
        out["limit_10s_a"][f"soh{soh:g}"] = {f"{s:g}": {
            "with_curve": round(L.limit(lim.CellState(s), 10.0, True)[0], 2),
            "voltage_and_rating_only": round(L0.limit(lim.CellState(s), 10.0, True)[0], 2)} for s in (0.1, 0.3, 0.5, 0.7, 0.9)}
    return out


# ------------------------------------------------------------------ 4. drive-cycle horizon prediction
def horizon_job(arg):
    T, c = arg
    p, tab, ft, th = setup()
    raw = data.load_lg(c, T)
    s = data.resample_1hz(raw)
    if np.max(np.abs(s.i)) < 0.5:
        return []
    q = tab.capacity(T)
    sv = json.loads((ROOT / "results/ecm/summary.json").read_text())["train_mean"]["2rc_refined"]
    f = est.EKF(p, tab, q, 1 + s.ah[0] / q, est.Tuning(sigma_v=round(1e-3 * sv, 4)))
    n, ii = len(s.i), s.i.tolist()
    err = {h: [] for h in HORIZONS}
    act = {h: [] for h in HORIZONS}
    for k in range(n):
        f.step(ii[k], float(s.v[k]), float(s.temp[k]), 1.0)      # f.x is now the prior for k + 1
        if k % 7 or k + 31 >= n:
            continue
        cell = thm.CoupledCell(p, tab, th, q, f.x[0], float(raw.temp[0]), t0=float(s.temp[k]), tab=ft)
        cell.v = [float(f.x[1]), float(f.x[2])]
        for m in range(1, 31):
            v, _, _ = cell.step(ii[k + m])
            if m in err:
                err[m].append(v - s.v[k + m])
                act[m].append(max(abs(x) for x in ii[k + 1:k + m + 1]) > 6.0)
    return [{"temp_c": T, "cycle": c, "horizon_s": h, "rmse_mv": round(1e3 * rms(err[h]), 2),
             "rmse_mv_above_6a": round(1e3 * rms(np.array(err[h])[act[h]]), 2) if any(act[h]) else "",
             "p99_abs_mv": round(1e3 * float(np.percentile(np.abs(err[h]), 99)), 1), "n": len(err[h])} for h in HORIZONS]


# ------------------------------------------------------------------ 5. closed loop
SC = {"soh": 0.85, "t_amb": 40.0, "soc0": 0.95, "soc_error": 0.05, "duration_s": 1500}


def request(t):
    """Demanded current [A]: 40 s at 18 A, 10 s regeneration at 6 A, 10 s at 4 A, repeated."""
    u = t % 60.0
    return 18.0 if u < 40.0 else (-6.0 if u < 50.0 else 4.0)


def closed_loop(p, tab, ft, th, growth, limited, plant_th=None, margin=None):
    """0.1 s plant and BMS fault logic, 1 s estimator and limiter with measured (noisy) inputs.
    plant_th: thermal constants of the plant when they differ from the limiter's."""
    cfg = limit_config() if margin is None else limit_config(t_margin=margin)
    rs = lim.resistance_scale(SC["soh"], growth)
    q = tab.capacity(SC["t_amb"]) * SC["soh"]
    plant = thm.CoupledCell(p, tab, plant_th or th, q, SC["soc0"], SC["t_amb"], dt=0.1, r_scale=rs, tab=ft)
    pa = ecm.EcmParams(p.n_rc, p.temps, p.soc, rs * p.r0, rs * p.r, p.tau)
    sv = json.loads((ROOT / "results/ecm/summary.json").read_text())["train_mean"]["2rc_refined"]
    f = est.EKF(pa, tab, q, SC["soc0"] - SC["soc_error"], est.Tuning(sigma_v=round(1e-3 * sv, 4)))
    L = lim.Limiter(ft, th, cfg, q, rs)
    guard = bms.Bms(bms.BmsConfig(), 1)
    rng = np.random.default_rng(7)
    log, wh, open_ = [], 0.0, False
    ld = lc = 0.0
    i = 0.0
    for k in range(int(SC["duration_s"] * 10)):
        t = 0.1 * k
        if k % 10 == 0:
            if k:                       # measurement of the last second -> state estimate
                f.step(i + 0.02 * rng.standard_normal(), plant.terminal(i) + 0.002 * rng.standard_normal(), tm, 1.0)
            tm = 0.105 * round((plant.temp + 0.03 * rng.standard_normal()) / 0.105)
            x = lim.CellState(float(min(max(f.x[0], 0.0), 1.0)), float(f.x[1]), float(f.x[2]), tm, SC["t_amb"])
            ld, lc = L.limit(x, 10.0)[0], L.limit(x, 10.0, True)[0]
            i = request(t)
            if limited:
                i = min(i, ld) if i > 0 else max(i, -lc)
        if open_:
            i = 0.0
        v = plant.terminal(i)
        y = guard.step(bms.BmsInputs([v], [plant.temp], i, v, True))
        if y.faults and not open_:
            open_ = True
            i, t_open = 0.0, t
            fault = [n for b, n in bms.FAULT_NAMES.items() if y.faults & b]
        wh += v * i * 0.1 / 3600
        if k % 10 == 9:
            log.append((t, request(t), i, v, plant.temp, plant.soc, ld, lc, f.x[0]))
        plant.step(i)
    a = np.array(log)
    on = np.abs(a[:, 2]) > 0
    dis = a[:, 2] > 0
    return a, {"net_energy_delivered_wh": round(wh, 2), "min_voltage_v": round(float(a[on, 3].min()), 3),
               "max_voltage_v": round(float(a[on, 3].max()), 3), "max_temp_c": round(float(a[:, 4].max()), 2),
               "seconds_below_v_min": int(np.sum(a[dis, 3] < cfg.v_min - 0.02)),
               "seconds_above_t_limit": int(np.sum(a[:, 4] > cfg.t_max)),
               "bms_fault": fault if open_ else None, "bms_fault_time_s": round(t_open, 1) if open_ else None,
               "end_soc": round(float(a[-1, 5]), 3)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    p, tab, ft, th = setup()
    cfg = limit_config()
    up = json.loads((ROOT / "results/thermal/summary.json").read_text())["under_prediction"]
    ratio = up["train"]["worst_peak_rise_ratio_measured_over_model"]
    ratio_ho = up["held_out"]["worst_peak_rise_ratio_measured_over_model"]
    bare = thm.OneState(PackConfig().c_th, PackConfig().r_th)
    plants = {"training_ratio": hotter(th, ratio), "held_out_ratio": hotter(th, ratio_ho), "bare_cell_constants": bare}
    growth, ageing, ox = oxford_growth()
    summ = {"config": {k: v for k, v in cfg.__dict__.items()}, "ageing_oxford": ageing}

    with Pool(4) as pool:
        g = [r for rr in pool.map(grid_job, [(growth, h, T) for h in GRID["soh"] for T in GRID["temp"]], chunksize=1) for r in rr]
        sc = [r for rr in pool.map(scan_job, [(growth, h) for h in (1.0, 0.8, 0.7)], chunksize=1) for r in rr]
        hz = [r for rr in pool.map(horizon_job, [(T, c) for T in data.LG_TEMPS for c in TEST], chunksize=1) for r in rr]
    write_csv(OUT / "grid.csv", g)
    write_csv(OUT / "horizon_prediction.csv", hz)
    nz = [r for r in g if r["limit_a"] > 0]
    aged = [r for r in g if r["soh"] < 1 and r["limit_a"] > 0]

    def over(rr, key, tol=1.0):
        return {"above_1mv": sum(r[key] > tol for r in rr), "of": len(rr), "max_mv": round(max(r[key] for r in rr), 1)}
    summ["grid"] = {"n_limits": len(g), "n_nonzero": len(nz), "axes": GRID, "horizons_s": HORIZONS,
                    "max_voltage_excess_mv_at_limit": round(max(r["excess_v_mv"] for r in nz), 3),
                    "max_soc_excess_pct_at_limit": round(max(r["excess_soc_pct"] for r in nz), 4),
                    "max_temp_excess_mk_at_limit": round(max(r["excess_t_mk"] for r in nz), 3),
                    "max_charge_rate_excess_ma_at_limit": max(r["excess_charge_rate_ma"] for r in nz if r["direction"] == "charge"),
                    "limits_set_by_prediction": sum(r["binding"] != "current_rating" for r in g),
                    "of_those_violated_2pct_above": sum(r["violated_2pct_above"] for r in g if r["binding"] != "current_rating"),
                    "binding": dict(sorted(Counter(r["binding"] for r in g).items())),
                    "binding_charge": dict(sorted(Counter(r["binding"] for r in g if r["direction"] == "charge").items())),
                    "predictive": over(nz, "excess_v_mv"),
                    "closed_form": over([r for r in g if r["closed_form_a"] > 0], "excess_v_mv_closed_form"),
                    "fresh_limits_on_aged_cell": over(aged, "excess_v_mv_fresh_cell")}

    summ["brute_force_scan"] = {"n_limits": len(sc), "current_steps": 200, "agree": sum(r[3] for r in sc)}
    lh = long_horizon(p, tab, ft, th, growth, plants)
    write_csv(OUT / "limits_300s.csv", lh)
    tb = [r for r in lh if r["binding"] == "temperature"]
    summ["horizon_300s"] = {"n_limits": len(lh), "binding": dict(sorted(Counter(r["binding"] for r in lh).items())),
                            "max_temp_excess_mk_at_limit": max(r["excess_t_mk"] for r in tb),
                            "end_temp_c_when_temperature_binds": [min(r["end_temp_c"] for r in tb), max(r["end_temp_c"] for r in tb)],
                            "min_temp_excess_mk_2pct_above": min(r["excess_t_mk_2pct_above"] for r in tb),
                            "limit_a_soc80": {f"{r['temp_c']}C_soh{r['soh']:g}": r["limit_a"] for r in lh if r["soc"] == 0.8}}

    mp = measured_pulses(p, tab, ft, th)
    write_csv(OUT / "measured_pulses.csv", mp)
    summ["measured_hppc_pulses"] = pulse_summary(mp)
    summ["horizon_prediction_held_out"] = {
        str(h): {"mean_rmse_mv": round(float(np.mean([r["rmse_mv"] for r in hz if r["horizon_s"] == h])), 2),
                 "mean_rmse_mv_above_6a": round(float(np.mean([r["rmse_mv_above_6a"] for r in hz if r["horizon_s"] == h
                                                               and r["rmse_mv_above_6a"] != ""])), 2),
                 "worst_p99_abs_mv": max(r["p99_abs_mv"] for r in hz if r["horizon_s"] == h),
                 "by_temp_mv": {str(T): round(float(np.mean([r["rmse_mv"] for r in hz if r["horizon_s"] == h and r["temp_c"] == T])), 2)
                                for T in data.LG_TEMPS}} for h in HORIZONS}
    summ["charge_limit_25C"] = charge_map(tab, ft, th, growth)
    a0, s0 = closed_loop(p, tab, ft, th, growth, False)
    a1, s1 = closed_loop(p, tab, ft, th, growth, True)
    summ["closed_loop"] = {"scenario": SC, "without_limiter": s0, "with_limiter": s1}
    # plants that heat up more than the limiter's thermal model expects
    keep = ("max_temp_c", "seconds_above_t_limit", "net_energy_delivered_wh", "bms_fault", "bms_fault_time_s")
    summ["thermal_margin"] = {
        "training_max_under_prediction_c": up["train"]["max_measured_minus_model_c"], "margin_used_c": cfg.t_margin,
        "held_out_max_under_prediction_c": up["held_out"]["max_measured_minus_model_c"],
        "heating_ratio": {"training_worst": ratio, "held_out_worst": ratio_ho,
                          "held_out_cycles_above_training_worst": up["held_out"]["cycles_above_training_ratio"]},
        "closed_loop": {n: {k: {a: r[a] for a in keep} for k, r in (
            ("without_limiter", closed_loop(p, tab, ft, th, growth, False, t)[1]),
            ("margin_0C", closed_loop(p, tab, ft, th, growth, True, t, 0.0)[1]),
            (f"margin_{cfg.t_margin:g}C", closed_loop(p, tab, ft, th, growth, True, t)[1]))} for n, t in plants.items()},
        "single_300s_limit_max_above_t_max_c": {n: max(r[f"above_t_max_c_{n}"] for r in lh) for n in plants}}
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(summ, f, indent=1)
        f.write("\n")
    plots(p, tab, ft, th, growth, cfg, ox, mp, a0, a1, s0)
    print(json.dumps(summ, indent=1))


def plots(p, tab, ft, th, growth, cfg, ox, mp, a0, a1, s0):
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.7), sharey=True)
    ss = np.linspace(0.05, 1.0, 120)
    col = {"current_rating": "0.8", "charge_rate_curve": "#f5b7b1", "voltage": "#aed6f1", "soc": "#d5f5e3"}
    for a, (soh, h) in zip(ax, ((1.0, 10), (0.8, 10), (0.8, 30))):
        q, rs = tab.capacity(25) * soh, lim.resistance_scale(soh, growth)
        L, L0 = (lim.Limiter(ft, th, c, q, rs) for c in (cfg, replace(cfg, chg_c_rate=())))
        r = [L.limit(lim.CellState(float(s)), h, True) for s in ss]
        for k in range(len(ss) - 1):
            a.axvspan(100 * ss[k], 100 * ss[k + 1], color=col.get(lim.CONSTRAINT_NAMES[r[k][2]], "w"), lw=0)
        a.plot(100 * ss, [L0.limit(lim.CellState(float(s)), h, True)[0] for s in ss], "k--", lw=1, label="voltage + rating only")
        a.plot(100 * ss, [x[0] for x in r], "r", lw=1.5, label="with charge-rate curve")
        a.set(xlabel="SOC [%]", title=f"{h} s charge limit, SOH {soh:g}, 25 °C")
        a.grid(False)
    ax[0].set_ylabel("A per cell")
    from matplotlib.patches import Patch
    ax[0].legend(handles=ax[0].lines[:2] + [Patch(color=v, label=k.replace("_", " ") + " binds") for k, v in col.items() if k != "soc"],
                 fontsize=7, loc="lower left")
    save(fig, OUT / "charge_limit_constraints.png")

    fig, ax = plt.subplots(1, 4, figsize=(15, 3.6))
    soc = np.linspace(0.05, 1.0, 58)
    for k, (T, col) in enumerate(((0, "#2471a3"), (10, "#17a589"), (25, "#d68910"), (40, "#c0392b"))):
        for soh, ls in ((1.0, "-"), (0.8, "--")):
            L = lim.Limiter(ft, th, cfg, tab.capacity(T) * soh, lim.resistance_scale(soh, growth))
            for a, chg in ((ax[0], False), (ax[1], True)):
                y = [L.limit(lim.CellState(s, temp=float(T), t_amb=float(T)), 10.0, chg)[1] for s in soc]
                a.plot(100 * soc, y, ls, color=col, lw=1.2, label=f"{T} °C, SOH {soh:g}")
    ax[0].set(title="10 s discharge power limit", xlabel="SOC [%]", ylabel="W per cell")
    ax[1].set(title="10 s charge power limit", xlabel="SOC [%]")
    ax[0].legend(fontsize=6)
    for d, mk in (("discharge", "o"), ("charge", "^")):
        rr = [r for r in mp if r["direction"] == d and r["v_end_meas"] != ""]
        ax[2].plot([r["v_end_meas"] for r in rr], [r["v_end_model"] for r in rr], mk, ms=3, alpha=0.7, label=f"{d} ({len(rr)})")
    ax[2].plot([2.7, 4.25], [2.7, 4.25], "k", lw=0.7)
    ax[2].set(title="Measured 10 s HPPC pulses", xlabel="measured end voltage [V]", ylabel="predicted [V]")
    ax[2].legend(fontsize=7)
    x = np.array([1 - r["soh"] for r in ox])
    ax[3].plot(100 * x, [r["r_ratio"] for r in ox], ".", ms=3, alpha=0.5)
    ax[3].plot([0, 30], [1, 1 + 0.3 * growth], "k", lw=1, label=f"1 + {growth:g} (1 - SOH)")
    ax[3].set(title="Oxford cells: resistance growth", xlabel="capacity fade [%]", ylabel="R / R fresh")
    ax[3].legend(fontsize=7)
    save(fig, OUT / "limits_overview.png")

    def panels(fig, ax):
        ax[0].plot(a0[:, 0] / 60, a0[:, 1], color="0.75", lw=0.8, label="requested")
        ls = [ax[0].plot([], [], color=c, lw=1, label=n)[0] for c, n in (("#2471a3", "no limiter"), ("#c0392b", "with limiter"))]
        ax[0].set(ylabel="current [A]", ylim=(-8, 20))
        lv = [ax[1].plot([], [], color=c, lw=1)[0] for c in ("#2471a3", "#c0392b")]
        ax[1].axhline(cfg.v_min, color="k", ls=":", lw=1)
        ax[1].axhline(2.5, color="k", ls="--", lw=0.8)
        ax[1].set(ylabel="cell voltage [V]", ylim=(2.2, 4.3))
        lt = [ax[2].plot([], [], color=c, lw=1.2)[0] for c in ("#2471a3", "#c0392b")]
        ax[2].axhline(cfg.t_max, color="k", ls=":", lw=1)
        ax[2].axhline(60, color="k", ls="--", lw=0.8)
        ax[2].set(ylabel="temperature [°C]", xlabel="time [min]", ylim=(38, 64), xlim=(0, a0[-1, 0] / 60))
        ax[0].legend(fontsize=7, ncol=3, loc="lower left")
        ax[0].set_title("Aged cell (85 % SOH) at 40 °C, simulated: dotted = limiter bound, dashed = BMS fault", fontsize=8)
        return ls, lv, lt

    def draw(ls, lv, lt, n):
        for j, a in enumerate((a0, a1)):
            t = a[:n, 0] / 60
            ls[j].set_data(t, a[:n, 2])
            lv[j].set_data(t, a[:n, 3])
            lt[j].set_data(t, a[:n, 4])

    fig, ax = plt.subplots(3, 1, figsize=(8.5, 6), sharex=True)
    draw(*panels(fig, ax), len(a0))
    save(fig, OUT / "closed_loop.png")
    from matplotlib.animation import FuncAnimation, PillowWriter
    fig, ax = plt.subplots(3, 1, figsize=(6.8, 5.2), sharex=True)
    h = panels(fig, ax)
    fig.tight_layout()
    anim = FuncAnimation(fig, lambda n: draw(*h, n), frames=np.linspace(10, len(a0), 60).astype(int), init_func=lambda: None)
    anim.save(OUT / "closed_loop.gif", writer=PillowWriter(fps=8))
    plt.close(fig)


if __name__ == "__main__":
    main()
