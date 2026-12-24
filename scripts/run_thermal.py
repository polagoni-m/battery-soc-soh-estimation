"""Reduced-order thermal model of the LG HG2 cell and its two-way coupling to the 2RC model.

1. Heat = resistive dissipation of the refined 2RC model (inputs: current, start SOC, start
   temperature). Entropic heat is left out; the table-implied dOCV/dT is reported.
2. One-state and two-state lumped models fitted on Mixed1 + Mixed2 (0/10/25/40 degC).
3. Open-loop validation of the surface temperature on the held-out UDDS, HWFET, LA92 and US06
   cycles against a constant-temperature baseline. Ambient = first temperature sample of the
   file (the chamber temperature is not logged).
4. Effect of the coupling on held-out terminal-voltage RMSE.

Writes results/thermal/.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import data, ecm, ocv as ocvmod, thermal as thm  # noqa: E402
from batt.estimators import FastTables  # noqa: E402
from batt.pack import PackConfig  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "thermal"
ECM = ROOT / "results" / "ecm"
TRAIN = ("Mixed1", "Mixed2")
TEST = ("UDDS", "HWFET", "LA92", "US06")
LABELS = {"c": "heat capacity C", "r": "resistance to ambient R", "cc": "core heat capacity Cc", "cs": "surface heat capacity Cs",
          "rcs": "core-to-surface resistance Rcs", "rsa": "surface-to-ambient resistance Rsa"}


def load_model():
    d = json.loads((ECM / "ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    return ecm.EcmParams.load(ECM / "ecm_2rc.json"), tab


def load_runs(names, tab):
    runs = []
    for T in data.LG_TEMPS:
        for c in names:
            raw = data.load_lg(c, T)
            s = data.resample_1hz(raw)
            if np.max(np.abs(s.i)) < 0.5:       # the 25 degC HWFET file holds only a rest period
                continue
            q = tab.capacity(T)
            dt = np.diff(raw.t)
            runs.append({"T": T, "c": c, "s": s, "ta": float(raw.temp[0]), "q": q, "soc0": 1.0 + s.ah[0] / q,
                         "step": float(np.median(np.diff(np.unique(np.round(raw.temp, 4))))),
                         "ms_ratio": float(np.sum(raw.i[:-1] ** 2 * dt) / np.sum(dt) / np.mean(s.i ** 2))})
    return runs


def rms(x):
    return float(np.sqrt(np.mean(np.asarray(x) ** 2)))


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    p, tab = load_model()
    ft = FastTables(p, tab)
    train, test = load_runs(TRAIN, tab), load_runs(TEST, tab)

    def coupled(r, one):
        return thm.simulate_coupled(p, tab, one, r["s"].i, r["q"], r["soc0"], r["ta"], tab=ft)

    # ---- fit; heat depends (weakly) on the predicted temperature, so iterate to a fixed point
    one = thm.OneState(45.0, 5.0)
    hist = []
    for _ in range(6):
        fr = [(coupled(r, one)["heat"], r["s"].temp, r["ta"]) for r in train]
        new, tr1 = thm.fit(thm.OneState, fr, [one.c, one.r])
        hist.append([new.c, new.r])
        done = abs(new.c / one.c - 1) < 1e-6 and abs(new.r / one.r - 1) < 1e-6
        one = new
        if done:
            break
    two, tr2 = thm.fit(thm.TwoState, fr, [0.7 * one.c, 0.3 * one.c, 1.0, one.r])

    # ---- identifiability
    ident = {"one_state": thm.jackknife(thm.OneState, one, fr)}
    for v in ident["one_state"].values():
        v["rel_ci95_pct"] = round(100.0 * v["t95"] * v["se"] / v["estimate"], 1)     # Student t, runs - 1
        for k in ("estimate", "se", "t95", "loo_min", "loo_max"):
            v[k] = round(v[k], 3)
    fac = [0.5, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0]
    prof = {}
    for cls, best, key in ((thm.OneState, one, "one_state"), (thm.TwoState, two, "two_state")):
        prof[key] = {n: [round(1e3 * x, 1) for x in thm.profile(cls, best, n, [getattr(best, n) * f for f in fac], fr)]
                     for n in cls.names}
    ident["profile_factor"] = fac
    # two-state fits from different starting points: equal RMSE, different parameters
    starts = [(0.9, 0.1, 0.3), (0.7, 0.3, 1.0), (0.5, 0.5, 2.0), (0.3, 0.7, 4.0), (0.6, 0.4, 0.2)]
    ms = [thm.fit(thm.TwoState, fr, [a * one.c, b * one.c, rcs, one.r]) for a, b, rcs in starts]
    ident["two_state_multistart"] = {
        "train_rmse_mk": [round(1e3 * r, 1) for _, r in ms],
        **{n: [round(getattr(x, n), 2) for x, _ in ms] for n in thm.TwoState.names}}
    # exact family with the same surface response (three transfer-function coefficients, four parameters)
    fam = [two.equivalent(cs) for cs in (10.0, 20.0, 30.0, 40.0)]
    ref = thm.surface_temperature(two, fr[0][0], fr[0][2])
    ident["two_state_equivalent_family"] = {
        **{n: [round(getattr(x, n), 2) for x in fam] for n in thm.TwoState.names},
        "max_surface_difference_c": max(float(f"{np.abs(thm.surface_temperature(x, fr[0][0], fr[0][2]) - ref).max():.1e}")
                                        for x in fam)}
    ident["profile_train_rmse_mk"] = prof

    # ---- bare-cell constants of the simulated pack (batt/pack.py) against the same data
    bare = PackConfig()
    k45 = minimize_scalar(lambda lr: np.sum(np.concatenate(
        [thm.surface_temperature(thm.OneState(bare.c_th, np.exp(lr)), q, ta) - y for q, y, ta in fr]) ** 2),
        bounds=(np.log(0.1), np.log(100.0)), method="bounded")
    alt = {"c_fixed_at_pack_value_r_refitted": thm.OneState(bare.c_th, float(np.exp(k45.x))),
           "pack_c_and_r": thm.OneState(bare.c_th, bare.r_th)}

    # ---- temperature validation (open loop)
    rows, traces = [], {}
    under, ratio_pk = {"train": [], "held_out": []}, {"train": [], "held_out": []}
    for split, runs in (("train", train), ("held_out", test)):
        for r in runs:
            y = r["s"].temp
            sim = coupled(r, one)
            t1 = sim["temp"]
            t2 = thm.surface_temperature(two, sim["heat"], r["ta"])
            # heat from the measured over-potential I (OCV - V): separates heat error from structure
            ocv = np.array([ft.ocv_and_slope(min(max(a, 0.0), 1.0), b)[0] for a, b in zip(sim["soc"], y)])
            tm = thm.surface_temperature(one, r["s"].i * (ocv - r["s"].v), r["ta"])
            pk = float(y.max() - r["ta"])
            rows.append({"split": split, "temp_c": r["T"], "cycle": r["c"], "t_ambient_c": round(r["ta"], 2),
                         "mean_heat_w": round(float(sim["heat"].mean()), 3),
                         "rmse_const_c": round(rms(y - r["ta"]), 3), "rmse_1state_c": round(rms(t1 - y), 3),
                         "rmse_2state_c": round(rms(t2 - y), 3),
                         "rmse_1state_measured_overpotential_c": round(rms(tm - y), 3),
                         "bias_1state_c": round(float(np.mean(t1 - y)), 3),
                         "max_abs_1state_c": round(float(np.abs(t1 - y).max()), 2),
                         "peak_rise_meas_c": round(pk, 2), "peak_rise_1state_c": round(float(t1.max() - r["ta"]), 2),
                         "peak_rise_err_1state_c": round(float(t1.max() - y.max()), 2),
                         "peak_rise_err_2state_c": round(float(t2.max() - y.max()), 2)})
            under[split].append(float(np.max(y - t1)))
            ratio_pk[split].append(pk / float(t1.max() - r["ta"]))
            traces[(r["T"], r["c"])] = (r["s"].t, y, t1, t2)
    write_csv(OUT / "temperature_validation.csv", rows)

    def agg(split, key, f=np.mean):
        return round(float(f([r[key] for r in rows if r["split"] == split])), 3)

    # ---- effect of the coupling on terminal voltage
    vrows = []
    for r in test:
        s = r["s"]
        rec = {"temp_c": r["T"], "cycle": r["c"]}
        for name, temp in (("nominal_chamber", float(r["T"])), ("start_temperature", r["ta"]),
                           ("measured_temperature", s.temp), ("coupled", None)):
            v = thm.simulate_coupled(p, tab, one, s.i, r["q"], r["soc0"], r["ta"], temp=temp, tab=ft)["v"]
            rec[f"rmse_mv_{name}"] = round(1e3 * rms(v - s.v), 2)
        vrows.append(rec)
    write_csv(OUT / "voltage_coupling.csv", vrows)
    vk = [k for k in vrows[0] if k.startswith("rmse_mv")]
    volt = {k[8:]: round(float(np.mean([r[k] for r in vrows])), 2) for k in vk}
    volt_t = {str(T): {k[8:]: round(float(np.mean([r[k] for r in vrows if r["temp_c"] == T])), 2) for k in vk}
              for T in data.LG_TEMPS}
    cb = [r["rmse_mv_coupled"] < r["rmse_mv_start_temperature"] for r in vrows]

    # ---- dOCV/dT implied by the per-temperature OCV tables (why entropic heat is left out)
    m = (tab.soc >= 0.1) & (tab.soc <= 0.9)
    slopes = [1e3 * (tab.ocv[j + 1] - tab.ocv[j]) / (tab.temps[j + 1] - tab.temps[j]) for j in range(3)]
    ent = {f"{int(tab.temps[j])}-{int(tab.temps[j + 1])}C": {
        "mean_mv_per_k": round(float(slopes[j][m].mean()), 2), "min": round(float(slopes[j][m].min()), 2),
        "max": round(float(slopes[j][m].max()), 2)} for j in range(3)}
    same = float(np.mean((np.sign(slopes[0]) == np.sign(slopes[1]))[m] & (np.sign(slopes[1]) == np.sign(slopes[2]))[m]))

    ratio = [r["ms_ratio"] for r in train + test]
    summary = {
        "sensor_step_c": round(float(np.median([r["step"] for r in train + test])), 3),
        "max_logged_temp_c": round(max(float(r["s"].temp.max()) for r in train + test), 2),
        "fit": {"one_state": {"c_j_per_k": round(one.c, 2), "r_k_per_w": round(one.r, 3),
                              "tau_s": round(one.c * one.r, 1), "train_rmse_c": round(tr1, 3)},
                "two_state": {"cc_j_per_k": round(two.cc, 2), "cs_j_per_k": round(two.cs, 2),
                              "rcs_k_per_w": round(two.rcs, 3), "rsa_k_per_w": round(two.rsa, 3),
                              "train_rmse_c": round(tr2, 3)},
                "coupled_fit_iterations": len(hist)},
        "identifiability": ident,
        "held_out": {"n_cycles": sum(r["split"] == "held_out" for r in rows),
                     **{f"mean_{k}": agg("held_out", k) for k in (
                         "rmse_const_c", "rmse_1state_c", "rmse_2state_c", "rmse_1state_measured_overpotential_c")},
                     "worst_rmse_1state_c": agg("held_out", "rmse_1state_c", np.max),
                     "worst_abs_error_1state_c": agg("held_out", "max_abs_1state_c", np.max),
                     "peak_rise_mae_1state_c": agg("held_out", "peak_rise_err_1state_c", lambda x: np.mean(np.abs(x))),
                     "peak_rise_mae_2state_c": agg("held_out", "peak_rise_err_2state_c", lambda x: np.mean(np.abs(x))),
                     "peak_rise_bias_1state_c": agg("held_out", "peak_rise_err_1state_c"),
                     "cycles_better_than_constant": sum(r["rmse_1state_c"] < r["rmse_const_c"]
                                                        for r in rows if r["split"] == "held_out"),
                     "cycles_two_state_better": sum(r["rmse_2state_c"] < r["rmse_1state_c"]
                                                    for r in rows if r["split"] == "held_out")},
        "held_out_by_cycle": {c: {k: round(float(np.mean([r[k] for r in rows if r["split"] == "held_out" and r["cycle"] == c])), 3)
                                  for k in ("rmse_const_c", "rmse_1state_c", "bias_1state_c", "peak_rise_meas_c",
                                            "peak_rise_err_1state_c")} for c in TEST},
        "voltage_rmse_mv_held_out": volt, "voltage_rmse_mv_by_temp": volt_t,
        "voltage_cycles_coupled_better_than_isothermal": f"{sum(cb)}/{len(cb)}",
        "table_docv_dt": {"soc_range": [0.1, 0.9], "pairs": ent, "fraction_of_soc_with_one_sign": round(same, 3)},
        "mean_square_current_10hz_over_1hz": {"mean": round(float(np.mean(ratio)), 3), "max": round(max(ratio), 3)}}
    # inputs for the temperature margin of the limiter (training) and the check of it (held out)
    summary["under_prediction"] = {k: {"max_measured_minus_model_c": round(max(under[k]), 3),
                                       "worst_peak_rise_ratio_measured_over_model": round(max(ratio_pk[k]), 3)}
                                   for k in under}
    summary["bare_cell_constants"] = {
        "pack_c_j_per_k": bare.c_th, "pack_r_k_per_w": bare.r_th,
        "fitted_over_pack_c": round(one.c / bare.c_th, 2), "pack_over_fitted_r": round(bare.r_th / one.r, 2),
        **{k: {"c_j_per_k": round(a.c, 2), "r_k_per_w": round(a.r, 3),
               "train_rmse_c": round(rms(np.concatenate([thm.surface_temperature(a, q, ta) - y for q, y, ta in fr])), 3),
               "held_out_mean_rmse_c": round(float(np.mean([rms(coupled(r, a)["temp"] - r["s"].temp) for r in test])), 3)}
           for k, a in alt.items()}}
    summary["under_prediction"]["held_out"]["cycles_above_training_ratio"] = sum(
        x > max(ratio_pk["train"]) for x in ratio_pk["held_out"])
    summary["held_out"]["error_reduction_vs_constant_pct"] = round(
        100 * (1 - summary["held_out"]["mean_rmse_1state_c"] / summary["held_out"]["mean_rmse_const_c"]), 1)
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(summary, f, indent=1)
        f.write("\n")
    meta = {"fitted_on": "Mixed1+Mixed2 at 0/10/25/40 degC, surface temperature", "heat": "2RC resistive dissipation",
            "source": "LG HG2 (Kollmeyer et al., CC BY 4.0); derived"}
    with open(OUT / "thermal_params.json", "w", newline="\n") as f:
        json.dump(thm.to_json(one, two, meta), f, indent=1)
        f.write("\n")

    # ---- plots
    fig, ax = plt.subplots(4, 4, figsize=(12, 8.5), sharey="row")
    for a, T in enumerate(data.LG_TEMPS):
        for b, c in enumerate(TEST):
            x = ax[a, b]
            if (T, c) not in traces:
                x.text(0.5, 0.5, "file holds a rest only", ha="center", transform=x.transAxes, fontsize=8)
                continue
            t, y, t1, t2 = traces[(T, c)]
            x.plot(t / 60, y, color="0.35", lw=0.8, label="measured surface")
            x.plot(t / 60, t1, color="#c0392b", lw=1.2, label="one-state model, open loop")
            x.axhline(y[0], color="#2471a3", ls=":", lw=1, label="constant start temperature")
            if a == 0:
                x.set_title(c)
            if b == 0:
                x.set_ylabel(f"{T} °C chamber\nT [°C]")
            if a == 3:
                x.set_xlabel("time [min]")
    ax[0, 0].legend(fontsize=6.5, loc="upper left")
    fig.suptitle("Held-out drive cycles: surface temperature predicted from the current and the start temperature")
    save(fig, OUT / "temperature_held_out.png")

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for x, key in zip(ax, ("one_state", "two_state")):
        for n, v in prof[key].items():
            x.semilogx(fac, v, "o-", ms=3, label=LABELS[n])
        x.set(xlabel="parameter value / best fit (other parameters refitted)", title=key.replace("_", "-"))
        x.legend()
    ax[0].set_ylabel("training RMSE [mK]")
    save(fig, OUT / "identifiability_profile.png")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
