"""How much does SOC estimation depend on knowing the cell temperature?

The EKF (2RC) and the EKF with a current-bias state run on the 15 held-out LG HG2 cycles with
different temperature inputs to the filter tables (R0, R_j, tau_j, OCV and capacity):
  sensor       logged surface temperature
  model        one-state thermal model driven by the filter's own state and the logged current,
               started at the first temperature sample (no sensor after that)
  stuck_X      constant X = 0, 10, 25, 40 degC (failed sensor / wrong substitute value)
"stuck" runs are repeated with the correct capacity to separate the capacity error from the
resistance/OCV error. Filter tuning is that of run_soc.py; nothing is tuned here.

Writes results/thermal_soc/.
"""
from __future__ import annotations

import csv
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from batt import data, estimators as est, thermal as thm  # noqa: E402
from batt.plotting import plt, save  # noqa: E402
from run_thermal import TEST, load_model  # noqa: E402

OUT = ROOT / "results" / "thermal_soc"
STUCK = (0, 10, 25, 40)
SCEN = {"nominal": dict(dsoc0=0.0, bias=0.0, sig_i=0.0, sig_v=0.0),
        "init_err": dict(dsoc0=-0.3, bias=0.0, sig_i=0.0, sig_v=0.0, start=0.2),
        "sensor_bias": dict(dsoc0=0.0, bias=0.10, sig_i=0.05, sig_v=0.005)}


def run(f, i, v, temp, th=None, t0=None, ta=None):
    """Filter run; temp is an array, or None to let the thermal model supply the temperature."""
    soc = np.empty(len(i))
    if temp is not None:
        for k in range(len(i)):
            soc[k] = f.step(float(i[k]), float(v[k]), float(temp[k]), 1.0)
        return soc, None
    a1, b1 = th.discrete(1.0)
    t, tt = float(t0), np.empty(len(i))
    n = f.n_rc
    for k in range(len(i)):
        tt[k] = t
        soc[k] = f.step(float(i[k]), float(v[k]), t, 1.0)
        r0, r, tau = f.tab.params(soc[k], t)
        a = [float(np.exp(-1.0 / x)) for x in tau]
        # RC voltages at the start of the step, recovered from the filter's prediction
        ib = float(i[k]) - (float(f.x[-1]) if f.est_bias else 0.0)
        v0 = [(float(f.x[1 + j]) - r[j] * (1 - a[j]) * ib) / a[j] for j in range(n)]
        t = ta + a1 * (t - ta) + b1 * thm.step_heat(ib, r0, r, tau, a, v0, 1.0)
    return soc, tt


def job(arg):
    T, c, sc = arg
    p, tab = load_model()
    th = thm.load_params(ROOT / "results/thermal/thermal_params.json")["one_state"]
    sv = json.loads((ROOT / "results/ecm/summary.json").read_text())["train_mean"]["2rc_refined"]
    tune = est.Tuning(sigma_v=round(1e-3 * sv, 4))
    raw = data.load_lg(c, T)
    s = data.resample_1hz(raw)
    if np.max(np.abs(s.i)) < 0.5:
        return [], None
    q = tab.capacity(T)
    ref = 1.0 + s.ah / q
    cfg = SCEN[sc]
    rng = np.random.default_rng([2026, T, TEST.index(c)])
    ni, nv = rng.standard_normal(len(s.t)), rng.standard_normal(len(s.t))
    k0 = int(cfg.get("start", 0.0) * len(s.t))
    i_m = (s.i + cfg["bias"] + cfg["sig_i"] * ni)[k0:]
    v_m = (s.v + cfg["sig_v"] * nv)[k0:]
    cases = [("sensor", s.temp[k0:], q), ("model", None, q)]
    for x in STUCK:
        cases.append((f"stuck_{x}", np.full(len(i_m), float(x)), tab.capacity(x)))
        if sc == "nominal":
            cases.append((f"stuck_{x}_true_capacity", np.full(len(i_m), float(x)), q))
    rows, tr = [], {}
    for fname, bias in (("EKF-2RC", False), ("EKF+bias-2RC", True)):
        for name, temp, qf in cases:
            f = est.EKF(p, tab, qf, float(ref[k0]) + cfg["dsoc0"], tune, est_bias=bias)
            # ambient = first sample of the file; mid-cycle starts take over at the last good reading
            ta = float(raw.temp[0])
            soc, tt = run(f, i_m, v_m, temp, th, ta if k0 == 0 else float(s.temp[k0]), ta)
            m = est.metrics(s.t[k0:], soc, ref[k0:])
            row = {"temp_c": T, "cycle": c, "scenario": sc, "filter": fname, "temperature_input": name,
                   "rmse_pct": round(100 * m["rmse"], 3), "max_abs_pct": round(100 * m["max_abs"], 3),
                   "final_abs_pct": round(100 * m["final_abs"], 3),
                   "temp_input_rmse_c": round(float(np.sqrt(np.mean(((tt if temp is None else temp) - s.temp[k0:]) ** 2))), 3)}
            rows.append(row)
            if (T, c, sc) == (0, "US06", "nominal"):
                tr[(fname, name)] = 100 * (soc - ref[k0:])
    return rows, ((T, c, s.t[k0:], tr) if tr else None)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [(T, c, sc) for T in data.LG_TEMPS for c in TEST for sc in SCEN]
    with Pool(4) as pool:
        res = pool.map(job, jobs, chunksize=1)
    rows = [r for a, _ in res for r in a]
    trace = next(b for _, b in res if b)
    with open(OUT / "metrics.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    def mean(key="rmse_pct", fn=np.mean, **sel):
        rr = [r[key] for r in rows if all(r[k] == v for k, v in sel.items())]
        return round(float(fn(rr)), 2)

    names = ["sensor", "model"] + [f"stuck_{x}" for x in STUCK]
    summ = {"n_cycles": len({(r["temp_c"], r["cycle"]) for r in rows}), "scenarios": SCEN, "mean_rmse_pct": {},
            "worst_max_abs_pct": {}, "mean_rmse_pct_by_actual_temp": {}, "true_capacity_by_actual_temp": {},
            "model_temperature_rmse_c": round(float(np.mean([r["temp_input_rmse_c"] for r in rows if r["scenario"] == "nominal"
                                                             and r["filter"] == "EKF-2RC" and r["temperature_input"] == "model"])), 3)}
    for f in ("EKF-2RC", "EKF+bias-2RC"):
        summ["mean_rmse_pct"][f] = {sc: {n: mean(scenario=sc, filter=f, temperature_input=n) for n in names} for sc in SCEN}
        summ["worst_max_abs_pct"][f] = {sc: {n: mean("max_abs_pct", np.max, scenario=sc, filter=f, temperature_input=n)
                                             for n in names} for sc in SCEN}
        summ["mean_rmse_pct_by_actual_temp"][f] = {
            str(T): {n: mean(scenario="nominal", filter=f, temperature_input=n, temp_c=T) for n in names} for T in data.LG_TEMPS}
        summ["true_capacity_by_actual_temp"][f] = {
            str(T): {f"stuck_{x}": mean(scenario="nominal", filter=f, temperature_input=f"stuck_{x}_true_capacity", temp_c=T)
                     for x in STUCK} for T in data.LG_TEMPS}
    with open(OUT / "summary.json", "w", newline="\n") as fh:
        json.dump(summ, fh, indent=1)
        fh.write("\n")

    # ---- plot: actual x assumed temperature, plus one trace
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw={"width_ratios": [1, 1, 1.5]})
    lab = ["sensor", "thermal\nmodel"] + [f"fixed\n{x} °C" for x in STUCK]
    for a, f in zip(ax, ("EKF-2RC", "EKF+bias-2RC")):
        m = np.array([[summ["mean_rmse_pct_by_actual_temp"][f][str(T)][n] for n in names] for T in data.LG_TEMPS])
        a.imshow(np.log(m), cmap="YlOrRd", aspect="auto")
        for y in range(m.shape[0]):
            for x in range(m.shape[1]):
                a.text(x, y, f"{m[y, x]:.2f}", ha="center", va="center", fontsize=9)
        a.set_xticks(range(len(names)), lab, fontsize=7)
        a.set_yticks(range(4), [f"{T} °C" for T in data.LG_TEMPS])
        a.set(title=f"{f}: SOC RMSE [%]", ylabel="actual chamber temperature")
        a.grid(False)
    T, c, t, tr = trace
    for n, col in (("sensor", "k"), ("model", "#c0392b"), ("stuck_25", "#2471a3"), ("stuck_40", "#d68910")):
        ax[2].plot(t / 60, tr[("EKF-2RC", n)], lw=1, color=col, label=n.replace("stuck_", "fixed ") + (" °C" if "stuck" in n else ""))
    ax[2].set(xlabel="time [min]", ylabel="SOC error [%]", title=f"{c} at {T} °C (held out), EKF-2RC")
    ax[2].legend(fontsize=7)
    save(fig, OUT / "soc_vs_temperature_input.png")
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
