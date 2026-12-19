"""Cell modelling on the LG HG2 data.

1. OCV-SOC: average of the C/20 charge and discharge branches, shifted to pass through the
   rested-voltage points of the HPPC test (1 h rests).
2. Stage 1: 1RC and 2RC Thevenin parameters (R0, R_j, tau_j) per HPPC SOC level and
   temperature (least squares on each pulse window) -> (T x SOC) lookup tables.
3. Stage 2: tables rescaled per temperature on the TRAINING drive cycles (Mixed1, Mixed2).
4. Validation on the held-out drive cycles UDDS, HWFET, LA92, US06 at 0/10/25/40 degC.

Outputs in results/ecm/; small CC BY 4.0 derivatives for CI in data/derived/.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import data, ecm, ocv as ocvmod  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "ecm"
DERIVED = ROOT / "data" / "derived"
TRAIN_CYCLES = ("Mixed1", "Mixed2")
TEST_CYCLES = ("UDDS", "HWFET", "LA92", "US06")


def build_ocv():
    rows, raw = [], {}
    for T in data.LG_TEMPS:
        s = data.load_lg("C20DisCh", T)
        sd, vd, sc, vc, q = ocvmod.branches_from_c20(s.t, s.i, s.v, s.ah)
        avg, vdg, vcg = ocvmod.average_branches(sd, vd, sc, vc)
        avg = ocvmod.make_monotone(avg)
        raw[T] = (vdg, vcg, avg, q)
        rows.append(avg)
    tab = ocvmod.OcvTable(np.array(data.LG_TEMPS, float), ocvmod.SOC_GRID.copy(), np.array(rows),
                          np.array([raw[T][3] for T in data.LG_TEMPS]))
    fits = {}
    for T in data.LG_TEMPS:
        _, r = ocvmod.fit_parametric(tab.soc, raw[T][2], "combined")
        _, r2 = ocvmod.fit_parametric(tab.soc, raw[T][2], "combined+poly")
        hyst = raw[T][1] - raw[T][0]
        m = (tab.soc >= 0.1) & (tab.soc <= 0.9)
        fits[T] = {"q_c20_ah": round(raw[T][3], 4),
                   "combined_model_rmse_mv": round(1e3 * r, 2),
                   "combined_plus_poly_rmse_mv": round(1e3 * r2, 2),
                   "c20_half_gap_mv_mean_soc10_90": round(1e3 * 0.5 * float(np.mean(hyst[m])), 2)}
    return tab, raw, fits


def load_cycles(names):
    out = {}
    for T in data.LG_TEMPS:
        for c in names:
            s = data.resample_1hz(data.load_lg(c, T))
            if np.max(np.abs(s.i)) < 0.5:   # the 25 degC HWFET file holds only a rest period
                continue
            out[(T, c)] = s
    return out


def sim_cycle(p, tab, s):
    q = tab.capacity(s.temp_amb)
    soc0 = 1.0 + s.ah[0] / q
    v, soc, _ = ecm.simulate(p, tab, s.i, 1.0, s.temp, soc0, q)
    return v, soc


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    tab_c20, raw, ocv_fits = build_ocv()

    # ---- HPPC windows and rested-OCV correction
    windows, rest = {}, {}
    for T in data.LG_TEMPS:
        s = data.load_lg("HPPC", T)
        windows[float(T)] = ecm.find_hppc_windows(s.t, s.i, s.v, s.ah, tab_c20.capacity(T), float(T))
        rest[float(T)] = ecm.rest_offsets(windows[float(T)], tab_c20)
    tab = tab_c20.corrected(rest)
    with open(OUT / "ocv_table.json", "w", newline="\n") as f:
        json.dump({"temps": tab.temps.tolist(), "soc": tab.soc.tolist(),
                   "ocv": np.round(tab.ocv, 6).tolist(), "q_ah": np.round(tab.q_ah, 6).tolist(),
                   "source": "LG HG2 C/20 + HPPC rests (Kollmeyer et al., CC BY 4.0); derived"}, f)
        f.write("\n")
    with open(DERIVED / "lg_hg2_ocv.csv", "w", newline="\n") as f:
        f.write("soc," + ",".join(f"ocv_{T}C" for T in data.LG_TEMPS) + "\n")
        for k, sc in enumerate(tab.soc):
            f.write(f"{sc:.3f}," + ",".join(f"{tab.ocv[j, k]:.5f}" for j in range(len(data.LG_TEMPS))) + "\n")
    summary = {"ocv": {str(k): v for k, v in ocv_fits.items()},
               "ocv_rest_offsets_mv": {str(int(T)): {"soc": np.round(sp, 3).tolist(),
                                                     "offset_mv": np.round(1e3 * off, 1).tolist()}
                                       for T, (sp, off) in rest.items()},
               "hppc_windows_per_temp": {str(int(k)): len(v) for k, v in windows.items()}}

    # ---- stage 1: HPPC identification
    hppc = {}
    for n in (1, 2):
        p, recs = ecm.identify(windows, tab, n)
        hppc[n] = p
        write_csv(OUT / f"hppc_fits_{n}rc.csv", recs)
        summary[f"hppc_window_fit_rmse_mv_median_{n}rc"] = round(float(np.median([r["rmse_mv"] for r in recs])), 2)
    p_c20, _ = ecm.identify(windows, tab_c20, 2)   # ablation: OCV without rest correction

    # ---- stage 2: refinement on training cycles
    train = load_cycles(TRAIN_CYCLES)
    test = load_cycles(TEST_CYCLES)
    refined, refine_info = {}, {}
    for n in (1, 2):
        tr = {}
        for (T, c), s in train.items():
            q = tab.capacity(T)
            tr.setdefault(float(T), []).append((s.i, s.v, s.temp, 1.0 + s.ah[0] / q, q))
        refined[n], refine_info[n] = ecm.refine_on_cycles(hppc[n], tab, tr)
        refined[n].save(OUT / f"ecm_{n}rc.json")
        hppc[n].save(OUT / f"ecm_{n}rc_hppc_only.json")
    summary["refinement"] = {f"{n}rc": {str(int(k)): v for k, v in refine_info[n].items()} for n in (1, 2)}

    # ---- validation on held-out cycles
    variants = {"1rc_hppc": hppc[1], "2rc_hppc": hppc[2], "1rc_refined": refined[1],
                "2rc_refined": refined[2]}
    rows, traces = [], {}
    for (T, c), s in test.items():
        row = {"temp_c": T, "cycle": c, "duration_s": int(s.t[-1]),
               "soc_end": round(float(1.0 + s.ah[-1] / tab.capacity(T)), 3)}
        for name, p in variants.items():
            v, soc = sim_cycle(p, tab, s)
            m = soc > 0.1
            row[f"rmse_mv_{name}"] = round(1e3 * ecm.rmse(v, s.v), 2)
            row[f"rmse_mv_{name}_soc_gt10"] = round(1e3 * ecm.rmse(v[m], s.v[m]), 2)
            row[f"max_mv_{name}"] = round(1e3 * float(np.max(np.abs(v - s.v))), 1)
            traces[(T, c, name)] = v
        v, _ = sim_cycle(p_c20, tab_c20, s)
        row["rmse_mv_2rc_hppc_c20ocv"] = round(1e3 * ecm.rmse(v, s.v), 2)
        rows.append(row)
    write_csv(OUT / "validation.csv", rows)
    train_rows = []
    for (T, c), s in train.items():
        r = {"temp_c": T, "cycle": c}
        for name, p in variants.items():
            v, _ = sim_cycle(p, tab, s)
            r[f"rmse_mv_{name}"] = round(1e3 * ecm.rmse(v, s.v), 2)
        train_rows.append(r)
    write_csv(OUT / "train_fit.csv", train_rows)

    agg = {}
    for key in [k for k in rows[0] if k.startswith("rmse_mv")]:
        agg[key] = round(float(np.mean([r[key] for r in rows])), 2)
    summary["validation_mean"] = agg
    summary["validation_mean_by_temp"] = {
        str(T): {name: round(float(np.mean([r[f"rmse_mv_{name}"] for r in rows if r["temp_c"] == T])), 2)
                 for name in variants} for T in data.LG_TEMPS}
    summary["validation_n_cycles"] = len(rows)
    summary["train_mean"] = {name: round(float(np.mean([r[f"rmse_mv_{name}"] for r in train_rows])), 2)
                             for name in variants}
    summary["selected_model_for_estimation"] = min(("1rc_refined", "2rc_refined"),
                                                   key=lambda k: summary["train_mean"][k])
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(summary, f, indent=1)
        f.write("\n")

    # ---- plots
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for j, T in enumerate(data.LG_TEMPS):
        ax[0].plot(tab.soc, tab.ocv[j], label=f"{T} °C")
    ax[0].set(xlabel="SOC", ylabel="OCV [V]", title="OCV-SOC tables used by the models")
    ax[0].legend()
    vdg, vcg, avg, _ = raw[25]
    ax[1].plot(tab.soc, vdg, lw=0.8, label="C/20 discharge")
    ax[1].plot(tab.soc, vcg, lw=0.8, label="C/20 charge")
    ax[1].plot(tab.soc, avg, "k--", lw=0.8, label="branch average")
    ax[1].plot(tab.soc, tab.ocv[2], "r", lw=1.0, label="+ HPPC rest correction (used)")
    sp, off = rest[25.0]
    ax[1].plot(sp, tab_c20(sp, 25.0) + off, "ro", ms=3, label="HPPC 1 h rest points")
    ax[1].set(xlabel="SOC", ylabel="V", title="25 °C")
    ax[1].legend(fontsize=7)
    save(fig, OUT / "ocv_soc.png")

    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    p = refined[2]
    for j, T in enumerate(p.temps):
        ax[0].plot(p.soc, 1e3 * p.r0[j], label=f"{T:.0f} °C")
        ax[1].plot(p.soc, 1e3 * p.r[0, j])
        ax[2].plot(p.soc, 1e3 * p.r[1, j])
    ax[0].set(xlabel="SOC", ylabel="R0 [mΩ]", title="2RC R0")
    ax[1].set(xlabel="SOC", ylabel="R1 [mΩ]", title="2RC R1 (fast branch)")
    ax[2].set(xlabel="SOC", ylabel="R2 [mΩ]", title="2RC R2 (slow branch)")
    ax[0].legend()
    save(fig, OUT / "ecm_params_2rc.png")

    s = test[(25, "US06")]
    fig, ax = plt.subplots(2, 1, figsize=(10, 5.5), sharex=True)
    ax[0].plot(s.t / 60, s.v, "k", lw=0.8, label="measured")
    for name in ("1rc_refined", "2rc_refined"):
        ax[0].plot(s.t / 60, traces[(25, "US06", name)], lw=0.7, label=name)
        ax[1].plot(s.t / 60, 1e3 * (traces[(25, "US06", name)] - s.v), lw=0.6, label=name)
    ax[0].set(ylabel="V", title="Held-out US06 at 25 °C: measured vs model")
    ax[0].legend()
    ax[1].set(xlabel="time [min]", ylabel="model - measured [mV]")
    ax[1].legend()
    save(fig, OUT / "validation_us06_25C.png")

    fig, ax = plt.subplots(figsize=(11, 3.8))
    x = np.arange(len(rows))
    wdt = 0.2
    for k, name in enumerate(variants):
        ax.bar(x + (k - 1.5) * wdt, [r[f"rmse_mv_{name}"] for r in rows], wdt, label=name)
    ax.set_xticks(x, [f"{r['cycle']}\n{r['temp_c']}°C" for r in rows], fontsize=7)
    ax.set(ylabel="RMSE [mV]", title="Terminal-voltage RMSE on held-out drive cycles (1 Hz)")
    ax.legend(fontsize=7)
    save(fig, OUT / "validation_rmse.png")

    # derived drive-cycle snippet for CI (CC BY 4.0; changed: 1 Hz bin means, first 1200 s)
    s = data.resample_1hz(data.load_lg("US06", 25))
    with open(DERIVED / "lg_hg2_us06_25C_1hz_head.csv", "w", newline="\n") as f:
        f.write("t_s,current_a_discharge_pos,voltage_v,ah,temp_c\n")
        for k in range(1200):
            f.write(f"{s.t[k]:.0f},{s.i[k]:.5f},{s.v[k]:.5f},{s.ah[k]:.6f},{s.temp[k]:.3f}\n")
    print(json.dumps({k: summary[k] for k in summary if k not in ("ocv_rest_offsets_mv",)}, indent=1))


if __name__ == "__main__":
    main()
