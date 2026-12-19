"""SOC estimation comparison on the held-out LG HG2 drive cycles (1 Hz).

Filters: Coulomb counting (CC), EKF (1RC and 2RC), UKF (2RC), EKF-2RC augmented with a
current-sensor bias state ("EKF+bias").
Scenarios (corruptions are added to the logged signals; RNG seeded):
  nominal     filter starts at the true SOC, logged signals as recorded
  init_err    filter started 20 % into the cycle (cell under load, not relaxed) with an
              SOC estimate 30 % below the truth
  sensor      +100 mA current-sensor bias, 50 mA current noise, 5 mV voltage noise
  capacity    filter capacity 10 % too high (unmodelled fade)
  combined    all of the above
Reference SOC = 1 + Ah/Q(T) from the tester's own Coulomb counter (0.1 % FS current accuracy)
and the C/20 capacity at the test temperature.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import data, ecm, estimators as est, ocv as ocvmod  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "soc"
ECM = ROOT / "results" / "ecm"
TEST_CYCLES = ("UDDS", "HWFET", "LA92", "US06")
SCENARIOS = {
    "nominal": dict(dsoc0=0.0, bias=0.0, sig_i=0.0, sig_v=0.0, qscale=1.0),
    "init_err": dict(dsoc0=-0.3, bias=0.0, sig_i=0.0, sig_v=0.0, qscale=1.0, start=0.2),
    "sensor": dict(dsoc0=0.0, bias=0.10, sig_i=0.05, sig_v=0.005, qscale=1.0),
    "capacity": dict(dsoc0=0.0, bias=0.0, sig_i=0.0, sig_v=0.0, qscale=1.10),
    "combined": dict(dsoc0=-0.3, bias=0.10, sig_i=0.05, sig_v=0.005, qscale=1.10, start=0.2),
}
FILTERS = ("CC", "EKF-1RC", "EKF-2RC", "UKF-2RC", "EKF+bias-2RC")


def load_ocv() -> ocvmod.OcvTable:
    d = json.loads((ECM / "ocv_table.json").read_text())
    return ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))


def make_filter(name, models, tab, q, soc0, tune):
    if name == "CC":
        return est.CoulombCounter(q, soc0)
    p = models[2] if "2RC" in name else models[1]
    if name.startswith("UKF"):
        return est.UKF(p, tab, q, soc0, tune)
    return est.EKF(p, tab, q, soc0, tune, est_bias="bias" in name)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tab = load_ocv()
    models = {n: ecm.EcmParams.load(ECM / f"ecm_{n}rc.json") for n in (1, 2)}
    ecm_sum = json.loads((ECM / "summary.json").read_text())
    # measurement-noise std = the model's mean terminal-voltage RMSE on the TRAINING cycles
    sigma_v = round(1e-3 * ecm_sum["train_mean"]["2rc_refined"], 4)
    tune = est.Tuning(sigma_v=sigma_v)
    rng = np.random.default_rng(2026)
    rows, traces = [], {}
    for T in data.LG_TEMPS:
        for c in TEST_CYCLES:
            s = data.resample_1hz(data.load_lg(c, T))
            if np.max(np.abs(s.i)) < 0.5:
                continue
            q = tab.capacity(T)
            ref = 1.0 + s.ah / q
            noise_i = rng.standard_normal(len(s.t))
            noise_v = rng.standard_normal(len(s.t))
            for sc, cfg in SCENARIOS.items():
                k0 = int(cfg.get("start", 0.0) * len(s.t))
                i_m = (s.i + cfg["bias"] + cfg["sig_i"] * noise_i)[k0:]
                v_m = (s.v + cfg["sig_v"] * noise_v)[k0:]
                for fname in FILTERS:
                    f = make_filter(fname, models, tab, q * cfg["qscale"], ref[k0] + cfg["dsoc0"], tune)
                    soc, dt_step = est.run_filter(f, i_m, v_m, s.temp[k0:], 1.0)
                    m = est.metrics(s.t[k0:], soc, ref[k0:])
                    row = {"temp_c": T, "cycle": c, "scenario": sc, "filter": fname,
                           **{k: round(v, 5) if np.isfinite(v) else "" for k, v in m.items()},
                           "us_per_step": round(1e6 * dt_step, 2)}
                    if fname == "EKF+bias-2RC":
                        row["bias_est_final_a"] = round(float(f.x[-1]), 4)
                    rows.append(row)
                    if T == 25 and c == "UDDS":
                        traces[(sc, fname)] = np.concatenate([np.full(k0, np.nan), soc])
                    print(T, c, sc, fname, round(m["rmse"], 4), round(m["max_abs"], 4), m["t_conv_s"], flush=True)
            if T == 25 and c == "UDDS":
                traces["ref"] = (s.t, ref)
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[-1]).index(k) if k in rows[-1] else 99)
    with open(OUT / "metrics.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    summ = {"sigma_v_used": sigma_v, "n_cycles": len({(r["temp_c"], r["cycle"]) for r in rows}),
            "scenarios": SCENARIOS, "by_scenario": {}}
    for sc in SCENARIOS:
        summ["by_scenario"][sc] = {}
        for fname in FILTERS:
            rr = [r for r in rows if r["scenario"] == sc and r["filter"] == fname]
            tc = [r["t_conv_s"] for r in rr if r["t_conv_s"] != ""]
            summ["by_scenario"][sc][fname] = {
                "rmse_pct_mean": round(100 * float(np.mean([r["rmse"] for r in rr])), 2),
                "rmse_pct_worst": round(100 * float(np.max([r["rmse"] for r in rr])), 2),
                "max_abs_pct_worst": round(100 * float(np.max([r["max_abs"] for r in rr])), 2),
                "final_abs_pct_mean": round(100 * float(np.mean([r["final_abs"] for r in rr])), 2),
                "converged_runs": f"{len(tc)}/{len(rr)}",
                "t_conv_s_median": round(float(np.median(tc)), 0) if tc else None,
                "us_per_step_median": round(float(np.median([r["us_per_step"] for r in rr])), 1)}
    with open(OUT / "summary.json", "w", newline="\n") as fh:
        json.dump(summ, fh, indent=1)
        fh.write("\n")

    # ---- plots
    t, ref = traces["ref"]
    fig, ax = plt.subplots(2, 2, figsize=(11, 6.5), sharex=True)
    for a, sc in zip(ax.flat, ("nominal", "init_err", "sensor", "combined")):
        a.plot(t / 60, 100 * ref, "k", lw=1.2, label="reference")
        for fname in FILTERS:
            a.plot(t / 60, 100 * traces[(sc, fname)], lw=0.8, label=fname)
        a.set(title=f"UDDS 25 °C: {sc}", ylabel="SOC [%]")
    ax[1, 0].set_xlabel("time [min]")
    ax[1, 1].set_xlabel("time [min]")
    ax[0, 0].legend(fontsize=7)
    save(fig, OUT / "soc_udds_25C.png")

    fig, ax = plt.subplots(figsize=(10, 3.8))
    x = np.arange(len(SCENARIOS))
    wd = 0.16
    for k, fname in enumerate(FILTERS):
        ax.bar(x + (k - 2) * wd, [summ["by_scenario"][sc][fname]["rmse_pct_mean"] for sc in SCENARIOS],
               wd, label=fname)
    ax.set_xticks(x, list(SCENARIOS))
    ax.set(ylabel="mean SOC RMSE [%]", title=f"SOC RMSE over {summ['n_cycles']} held-out drive cycles",
           yscale="log")
    ax.legend(fontsize=7)
    save(fig, OUT / "soc_rmse_by_scenario.png")
    make_gif(t, ref, traces)
    print(json.dumps(summ["by_scenario"], indent=1))


def make_gif(t, ref, traces):
    """Animated SOC estimate (combined-fault scenario) for the README."""
    from matplotlib.animation import FuncAnimation, PillowWriter
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.plot(t / 60, 100 * ref, "k", lw=1.5, label="reference (lab Coulomb count)")
    lines = {f: ax.plot([], [], lw=1.2, label=f)[0] for f in ("CC", "EKF-2RC", "UKF-2RC", "EKF+bias-2RC")}
    ax.set(xlim=(0, t[-1] / 60), ylim=(0, 105), xlabel="time [min]", ylabel="SOC [%]",
           title="UDDS 25 °C: 30 % initial error + 100 mA sensor bias + 10 % capacity error")
    ax.title.set_fontsize(8)
    ax.legend(fontsize=7, loc="lower left")
    frames = np.linspace(10, len(t), 60).astype(int)

    def upd(n):
        for f, ln in lines.items():
            ln.set_data(t[:n] / 60, 100 * traces[("combined", f)][:n])
        return list(lines.values())

    anim = FuncAnimation(fig, upd, frames=frames, blit=True)
    anim.save(OUT / "soc_demo.gif", writer=PillowWriter(fps=8))
    plt.close(fig)


if __name__ == "__main__":
    main()
