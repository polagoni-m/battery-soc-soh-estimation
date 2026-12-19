"""SOH (capacity fade) estimation and end-of-life prediction on the Oxford Battery
Degradation Dataset 1 (8 Kokam 740 mAh pouch cells, Artemis urban drive-cycle ageing at 40 degC,
characterisation every 100 cycles). Every model is evaluated leave-one-cell-out: the test
cell's data is never used to fit anything that is applied to it.

Reference SOH = 1C discharge capacity / the cell's capacity at cycle 0.
Methods:
  A. feature regression: ridge model on pseudo-OCV-charge features (partial-charge capacity
     3.60-3.95 V, ICA peak height/position, ICA area) -> capacity; plus a 1-feature variant.
  B. recursive least squares on partial-charge windows: capacity = dAh / dSOC with dSOC taken
     from a fresh-cell OCV map (what a BMS can do with rested-voltage readings).
EOL (80 % SOH) prediction at cycles 1000..4000: (i) linear extrapolation of the last 5
checkpoints, (ii) power-law fade model with a Gaussian prior learnt from the training cells.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import data, soh  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "soh"
WINDOWS = [(3.60, 3.95), (3.70, 4.05), (3.50, 3.90)]
CHECKPOINTS = (1000, 2000, 3000, 4000)
THR = 0.8


def build_table(ox):
    rows = []
    for c, d in ox.items():
        cap0 = None
        for cyc, rec in d.items():
            cap = soh.capacity_from_discharge(rec["C1dc"]["q"])
            cap0 = cap0 or cap
            o = rec["OCVch"]
            f = soh.features(o["v"], o["q"])
            rows.append({"cell": c, "cycle": cyc, "cap_mah": cap, "soh": cap / cap0, **dict(zip(soh.FEATURE_NAMES, f))})
    return rows


def fresh_ocv_map(ox, cells):
    """Average SOC(V) map of the pseudo-OCV charge at cycle 0 over the given cells."""
    grid = soh.V_GRID
    socs = []
    for c in cells:
        o = ox[c][0]["OCVch"]
        qg = soh.q_of_v(o["v"], o["q"])
        socs.append(qg / (o["q"].max() - o["q"].min()))
    return grid, np.nanmean(np.array(socs), axis=0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ox = data.load_oxford()
    cells = sorted(ox)
    rows = build_table(ox)
    with open(OUT / "features.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})
    X = np.array([[r[k] for k in soh.FEATURE_NAMES] for r in rows])
    y = np.array([r["cap_mah"] for r in rows])
    cell = np.array([r["cell"] for r in rows])
    cyc = np.array([r["cycle"] for r in rows])

    # ---- A: feature regression, leave-one-cell-out
    pred_all = np.zeros_like(y)
    pred_1f = np.zeros_like(y)
    for c in cells:
        tr, te = cell != c, cell == c
        pred_all[te] = soh.Ridge(1e-3).fit(X[tr], y[tr]).predict(X[te])
        pred_1f[te] = soh.Ridge(1e-6).fit(X[tr][:, :1], y[tr]).predict(X[te][:, :1])

    # ---- B: RLS on partial-charge windows with a fresh-cell OCV map (LOCO map)
    pred_rls = np.zeros_like(y)
    for c in cells:
        grid, smap = fresh_ocv_map(ox, [k for k in cells if k != c])
        rls = soh.ScalarRLS(theta0=data.OX_NOMINAL_MAH, p0=1e4, lam=0.9)
        for j in np.flatnonzero(cell == c):
            o = ox[c][int(cyc[j])]["OCVch"]
            qg = soh.q_of_v(o["v"], o["q"])
            for lo, hi in WINDOWS:
                dq = float(np.interp(hi, grid, qg) - np.interp(lo, grid, qg))
                ds = float(np.interp(hi, grid, smap) - np.interp(lo, grid, smap))
                rls.update(ds, dq)
            pred_rls[j] = rls.theta

    # checkpoints where the 1C capacity drops abruptly between neighbours (>= 25 mAh below both
    # neighbours, e.g. cell 5 at its last checkpoint); reported separately, never removed
    anomalous = np.zeros(len(y), bool)
    for c in cells:
        idx = np.flatnonzero(cell == c)
        for a, j in enumerate(idx):
            nb = [y[idx[b]] for b in (a - 1, a + 1) if 0 <= b < len(idx)]
            anomalous[j] = all(y[j] < v - 25.0 for v in nb)

    def err_stats(pred):
        e = pred - y
        cap0 = np.array([y[(cell == c) & (cyc == 0)][0] for c in cell])
        es = 100 * e / cap0
        per_cell = {int(c): round(float(np.sqrt(np.mean(e[cell == c] ** 2))), 2) for c in cells}
        return {"mae_mah": round(float(np.mean(np.abs(e))), 2), "rmse_mah": round(float(np.sqrt(np.mean(e ** 2))), 2),
                "max_abs_mah": round(float(np.max(np.abs(e))), 2),
                "mae_soh_pct": round(float(np.mean(np.abs(es))), 2), "max_abs_soh_pct": round(float(np.max(np.abs(es))), 2),
                "max_abs_mah_excl_anomalous": round(float(np.max(np.abs(e[~anomalous]))), 2),
                "max_abs_soh_pct_excl_anomalous": round(float(np.max(np.abs(es[~anomalous]))), 2),
                "rmse_mah_per_cell": per_cell}

    summary = {"n_cells": len(cells), "n_checkpoints": int(len(y)),
               "anomalous_checkpoints": [[int(cell[j]), int(cyc[j]), round(float(y[j]), 1)] for j in np.flatnonzero(anomalous)],
               "capacity_range_mah": [round(float(y.min()), 1), round(float(y.max()), 1)],
               "soh_estimation": {"ridge_4_features": err_stats(pred_all),
                                  "linear_partial_charge_only": err_stats(pred_1f),
                                  "rls_partial_windows_fresh_ocv_map": err_stats(pred_rls),
                                  "no_update_nominal_740": err_stats(np.full_like(y, data.OX_NOMINAL_MAH))}}
    with open(OUT / "soh_predictions.csv", "w", newline="\n") as f:
        f.write("cell,cycle,cap_mah,ridge4_mah,partial1_mah,rls_mah\n")
        for k in range(len(y)):
            f.write(f"{cell[k]},{cyc[k]},{y[k]:.2f},{pred_all[k]:.2f},{pred_1f[k]:.2f},{pred_rls[k]:.2f}\n")

    # ---- EOL / RUL prediction
    traj = {c: (cyc[cell == c], y[cell == c] / y[(cell == c) & (cyc == 0)][0]) for c in cells}
    actual = {c: soh.eol_crossing(*traj[c], THR) for c in cells}
    rul_rows = []
    for c in cells:
        others = [k for k in cells if k != c]
        ab = np.array([soh.fit_power_law(*traj[k]) for k in others])
        th = np.stack([np.log(ab[:, 0]), ab[:, 1]], 1)
        mu, cov = th.mean(0), np.cov(th.T) + 1e-6 * np.eye(2)
        n_c, s_c = traj[c]
        for cp in CHECKPOINTS:
            if not np.isfinite(actual[c]) or cp >= actual[c]:
                continue
            m = n_c <= cp
            lin = soh.linear_eol(n_c[m], s_c[m], THR)
            a, b = soh.map_power_law(n_c[m], s_c[m], mu, cov)
            pl = soh.power_law_eol(a, b, THR)
            prior_only = soh.power_law_eol(np.exp(mu[0]), mu[1], THR)
            rul_rows.append({"cell": c, "checkpoint": cp, "actual_eol": round(actual[c], 0),
                             "actual_rul": round(actual[c] - cp, 0),
                             "linear_eol": round(lin, 0), "powerlaw_map_eol": round(pl, 0),
                             "prior_only_eol": round(prior_only, 0)})
    with open(OUT / "rul.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rul_rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rul_rows)
    rul_sum = {}
    for cp in CHECKPOINTS:
        rr = [r for r in rul_rows if r["checkpoint"] == cp]
        if not rr:
            continue
        rul_sum[str(cp)] = {"n_cells": len(rr)}
        for k in ("linear_eol", "powerlaw_map_eol", "prior_only_eol"):
            e = np.array([r[k] - r["actual_eol"] for r in rr])
            rel = np.array([abs(r[k] - r["actual_eol"]) / r["actual_rul"] for r in rr])
            rul_sum[str(cp)][k] = {"mae_cycles": round(float(np.mean(np.abs(e))), 0),
                                   "max_abs_cycles": round(float(np.max(np.abs(e))), 0),
                                   "mean_abs_rel_rul_err_pct": round(100 * float(np.mean(rel)), 1)}
    summary["eol_threshold_soh"] = THR
    summary["actual_eol_cycles"] = {str(c): round(v, 0) for c, v in actual.items()}
    summary["rul"] = rul_sum
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(summary, f, indent=1)
        f.write("\n")

    # ---- plots
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for c in cells:
        ax[0].plot(*traj[c], ".-", ms=3, lw=0.8, label=f"cell {c}")
    ax[0].axhline(THR, color="k", ls="--", lw=0.8)
    ax[0].set(xlabel="drive cycles", ylabel="SOH (1C capacity / initial)", title="Capacity fade (Oxford, 40 °C)")
    ax[0].legend(fontsize=6, ncol=2)
    o = ox[1]
    for k in (0, 2000, 4000, 8200):
        if k in o:
            ax[1].plot(soh.V_GRID, soh.ica(o[k]["OCVch"]["v"], o[k]["OCVch"]["q"]), lw=0.9, label=f"cycle {k}")
    ax[1].set(xlabel="V", ylabel="dQ/dV [mAh/V]", title="ICA of pseudo-OCV charge, cell 1")
    ax[1].legend(fontsize=7)
    ax[2].plot(y, pred_all, ".", ms=3, label="ridge, 4 features")
    ax[2].plot(y, pred_rls, ".", ms=3, label="RLS, fresh OCV map")
    ax[2].plot([y.min(), y.max()], [y.min(), y.max()], "k--", lw=0.8)
    ax[2].set(xlabel="measured capacity [mAh]", ylabel="estimated [mAh]", title="Leave-one-cell-out estimates")
    ax[2].legend(fontsize=7)
    save(fig, OUT / "soh_overview.png")

    fig, ax = plt.subplots(figsize=(7, 3.6))
    x = np.arange(len(rul_sum))
    for k, (name, lbl) in enumerate((("linear_eol", "linear (last 5 pts)"),
                                     ("powerlaw_map_eol", "power law + population prior"),
                                     ("prior_only_eol", "population prior only"))):
        ax.bar(x + (k - 1) * 0.27, [rul_sum[cp][name]["mae_cycles"] for cp in rul_sum], 0.27, label=lbl)
    ax.set_xticks(x, [f"at {cp}\n(n={rul_sum[cp]['n_cells']})" for cp in rul_sum])
    ax.set(ylabel="mean |EOL error| [cycles]", title="End-of-life (80 % SOH) prediction error, leave-one-cell-out")
    ax.legend(fontsize=7)
    save(fig, OUT / "rul_error.png")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
