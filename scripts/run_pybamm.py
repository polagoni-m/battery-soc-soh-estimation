"""Physics-based comparison: PyBaMM single-particle models vs the fitted ECM, on LG HG2
current profiles at 25 degC.

Electrochemical parameters: Chen et al. 2020 ("Chen2020" in PyBaMM), measured on an LG M50
21700 cell (NMC811 / graphite-SiOx, 5 Ah). That is a DIFFERENT cell from the LG HG2 18650
(3 Ah) in the data: nothing here is fitted to the HG2. The HG2 current is scaled by the
capacity ratio (C-rate matching) and the model starts at the same SOC.

Variants: SPM and SPMe with the published parameters, and "SPMe_cal": SPMe with four scalars
(contact resistance, negative/positive particle diffusivity scale, electrolyte transport scale)
fitted on the TRAINING drive cycle (Mixed1, 25 degC) - the same split the ECM uses.

Reported per profile (HPPC window at ~50 % SOC, held-out UDDS and US06):
  * terminal-voltage RMSE vs measured for SPM, SPMe, SPMe_cal and the fitted 2RC ECM
  * "dynamic" RMSE: error of (equilibrium voltage - terminal voltage), which removes the
    OCV-curve mismatch between the two cells and compares only the overpotential response
  * internal states: negative-particle surface vs average stoichiometry, reaction and
    concentration overpotentials.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import data, ecm, ocv as ocvmod  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "pybamm"
T_C = 25


def load_ecm():
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    return ecm.EcmParams.load(ROOT / "results/ecm/ecm_2rc.json"), tab


def chen_capacity() -> float:
    import pybamm
    return float(pybamm.ParameterValues("Chen2020")["Nominal cell capacity [A.h]"])


CALIB_NAMES = ["contact_resistance_ohm", "neg_particle_diffusivity_scale", "pos_particle_diffusivity_scale",
               "electrolyte_transport_scale"]


def run_pybamm(model_name, t, i_cell, soc0, scale, calib=None):
    """Solve SPM/SPMe on a current profile (HG2 current x scale). calib = [log10 R_c,
    log10 Dn scale, log10 Dp scale, log10 electrolyte diffusivity+conductivity scale]."""
    import pybamm
    if model_name == "SPM":
        model = pybamm.lithium_ion.SPM()
    else:
        model = pybamm.lithium_ion.SPMe(options={"contact resistance": "true"})
    pv = pybamm.ParameterValues("Chen2020")
    pv["Lower voltage cut-off [V]"] = 2.0          # let the model run through the measured profile
    pv["Upper voltage cut-off [V]"] = 4.4
    if calib is not None:
        c = 10.0 ** np.asarray(calib, float)
        pv["Contact resistance [Ohm]"] = float(c[0])
        pv["Negative particle diffusivity [m2.s-1]"] = 3.3e-14 * float(c[1])
        pv["Positive particle diffusivity [m2.s-1]"] = 4e-15 * float(c[2])
        d0, k0 = pv["Electrolyte diffusivity [m2.s-1]"], pv["Electrolyte conductivity [S.m-1]"]
        ke = float(c[3])
        pv["Electrolyte diffusivity [m2.s-1]"] = lambda c_e, T: ke * d0(c_e, T)
        pv["Electrolyte conductivity [S.m-1]"] = lambda c_e, T: ke * k0(c_e, T)
    elif model_name == "SPMe":
        pv["Contact resistance [Ohm]"] = 0.0
    pv["Current function [A]"] = pybamm.Interpolant(t, i_cell * scale, pybamm.t, interpolator="linear")
    sim = pybamm.Simulation(model, parameter_values=pv, solver=pybamm.IDAKLUSolver(rtol=1e-6, atol=1e-8))
    sol = sim.solve(t_eval=[t[0], t[-1]], t_interp=t, initial_soc=float(soc0))
    n = len(sol["Time [s]"].entries)
    get = lambda k: np.asarray(sol[k].entries[:n], float)  # noqa: E731
    return {"n": n, "v": get("Voltage [V]"), "ocv": get("Bulk open-circuit voltage [V]"),
            "neg_surf": get("X-averaged negative particle surface stoichiometry"),
            "neg_avg": get("Average negative particle stoichiometry"),
            "eta_r": get("X-averaged battery reaction overpotential [V]"),
            "eta_c": get("X-averaged battery concentration overpotential [V]")}


def calibrate(tab, q, scale):
    """Fit 4 transport/resistance scalars of the SPMe to the TRAINING cycle (Mixed1, 25 degC)
    on the dynamic (OCV-mismatch-free) voltage error, 5 s samples."""
    from scipy.optimize import least_squares
    s = data.resample_1hz(data.load_lg("Mixed1", T_C), dt=5.0)
    soc_ref = 1.0 + s.ah / q
    tt = s.t - s.t[0]
    eta_meas = tab(soc_ref, T_C) - s.v
    hist = []

    def res(x):
        try:
            r = run_pybamm("SPMe", tt, s.i, soc_ref[0], scale, x)
            e = np.full(len(tt), 0.5)
            e[:r["n"]] = (r["ocv"] - r["v"]) - eta_meas[:r["n"]]
        except Exception:  # solver failure -> large residual
            e = np.full(len(tt), 1.0)
        hist.append(float(np.sqrt(np.mean(e ** 2))))
        return e

    x0 = np.array([-3.0, 0.0, 0.0, 0.0])
    sol = least_squares(res, x0, bounds=([-5, -2, -2, -2], [-1, 2, 2, 2]), diff_step=0.05, max_nfev=40)
    return sol.x, {"train_cycle": "Mixed1 25 degC (5 s samples)", "rmse_mv_start": round(1e3 * hist[0], 1),
                   "rmse_mv_end": round(1e3 * float(np.sqrt(np.mean(sol.fun ** 2))), 1), "n_solves": len(hist),
                   "params": {k: float(10.0 ** v) for k, v in zip(CALIB_NAMES, sol.x)}}


def profiles(tab):
    q = tab.capacity(T_C)
    out = {}
    s = data.load_lg("HPPC", T_C)
    wins = ecm.find_hppc_windows(s.t, s.i, s.v, s.ah, q, float(T_C))
    w = min(wins, key=lambda w: abs(np.mean(w.soc) - 0.5))
    cands = np.flatnonzero((s.v == w.v[0]) & (s.i == w.i[0]))
    t0 = next(c for c in cands if np.array_equal(s.v[c:c + len(w.v)], w.v))
    sl = slice(t0, t0 + len(w.t))
    ser = data.Series("HPPC_soc50", float(T_C), s.t[sl] - s.t[sl][0], s.i[sl], s.v[sl], s.ah[sl], s.temp[sl])
    out["HPPC_window_soc50"] = data.resample_1hz(ser)
    for c in ("UDDS", "US06"):
        out[c] = data.resample_1hz(data.load_lg(c, T_C))
    return out


def rmse(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    p, tab = load_ecm()
    q = tab.capacity(T_C)
    res = {"parameter_set": "Chen2020 (LG M50 21700, NMC811/graphite-SiOx, 5 Ah)",
           "data_cell": "LG HG2 18650, 3 Ah nominal (C/20 capacity at 25 degC: %.4f Ah)" % q,
           "temperature_c": T_C, "current_scale": None, "profiles": {}}
    traces = {}
    scale = chen_capacity() / q
    res["current_scale"] = round(scale, 4)
    calib_x, res["spme_calibration"] = calibrate(tab, q, scale)
    print(res["spme_calibration"], flush=True)
    for name, s in profiles(tab).items():
        soc_ref = 1.0 + s.ah / q
        soc0 = float(soc_ref[0])
        v_ecm, _, _ = ecm.simulate(p, tab, s.i, 1.0, s.temp, soc0, q)
        ocv_meas = tab(soc_ref, T_C)
        row = {"duration_s": int(s.t[-1]), "soc_start": round(soc0, 3), "soc_end": round(float(soc_ref[-1]), 3),
               "i_max_a": round(float(s.i.max()), 2)}
        tt = s.t - s.t[0]
        for mname in ("SPM", "SPMe", "SPMe_cal"):
            r = run_pybamm(mname.replace("_cal", ""), tt, s.i, soc0, scale,
                           calib_x if mname.endswith("_cal") else None)
            n = r["n"]
            m10 = soc_ref[:n] > 0.1
            row[f"{mname}_solved_fraction"] = round(n / len(tt), 4)
            row[f"{mname}_rmse_mv"] = round(1e3 * rmse(r["v"], s.v[:n]), 1)
            row[f"{mname}_rmse_mv_soc_gt10"] = round(1e3 * rmse(r["v"][m10], s.v[:n][m10]), 1)
            row[f"{mname}_dynamic_rmse_mv"] = round(1e3 * rmse(r["ocv"] - r["v"], ocv_meas[:n] - s.v[:n]), 1)
            row[f"{mname}_max_conc_overpotential_mv"] = round(1e3 * float(np.max(np.abs(r["eta_c"]))), 1)
            row[f"{mname}_min_neg_surface_stoich"] = round(float(np.min(r["neg_surf"])), 4)
            row[f"{mname}_max_surface_minus_avg_neg_stoich"] = round(float(np.max(np.abs(r["neg_surf"] - r["neg_avg"]))), 4)
            traces[(name, mname)] = r
        m10 = soc_ref > 0.1
        row["ECM2RC_rmse_mv"] = round(1e3 * rmse(v_ecm, s.v), 1)
        row["ECM2RC_rmse_mv_soc_gt10"] = round(1e3 * rmse(v_ecm[m10], s.v[m10]), 1)
        row["ECM2RC_dynamic_rmse_mv"] = round(1e3 * rmse(ocv_meas - v_ecm, ocv_meas - s.v), 1)
        # error by SOC band for the ECM and SPMe dynamic response (where does each break down?)
        bands = [(0.0, 0.1), (0.1, 0.3), (0.3, 1.01)]
        r = traces[(name, "SPMe_cal")]
        n = r["n"]
        e_ecm = (ocv_meas - v_ecm) - (ocv_meas - s.v)
        e_spme = (r["ocv"] - r["v"]) - (ocv_meas[:n] - s.v[:n])
        row["dynamic_rmse_mv_by_soc_band"] = {}
        for lo, hi in bands:
            mb = (soc_ref >= lo) & (soc_ref < hi)
            mbn = mb[:n]
            if mb.sum() < 30:
                continue
            row["dynamic_rmse_mv_by_soc_band"][f"{lo:.1f}-{min(hi, 1.0):.1f}"] = {
                "ECM2RC": round(1e3 * float(np.sqrt(np.mean(e_ecm[mb] ** 2))), 1),
                "SPMe_cal": round(1e3 * float(np.sqrt(np.mean(e_spme[mbn] ** 2))), 1) if mbn.sum() else None}
        # does the ECM error grow where the electrochemical model predicts solid-diffusion
        # limitation (negative-particle surface stoichiometry far below its average)?
        gap = r["neg_avg"] - r["neg_surf"]
        for lbl, mk in (("gap_lt_0p02", gap < 0.02), ("gap_ge_0p02", gap >= 0.02)):
            if mk.sum() >= 30:
                row[f"ECM2RC_dynamic_rmse_mv_when_spme_cal_{lbl}"] = round(1e3 * float(np.sqrt(np.mean(e_ecm[:n][mk] ** 2))), 1)
                row[f"samples_{lbl}"] = int(mk.sum())
        res["profiles"][name] = row
        traces[(name, "meas")] = (s, soc_ref, v_ecm, ocv_meas)
        print(name, json.dumps(row), flush=True)
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(res, f, indent=1)
        f.write("\n")

    # ---- plots
    for name in res["profiles"]:
        s, soc_ref, v_ecm, ocv_meas = traces[(name, "meas")]
        fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
        tm = (s.t - s.t[0]) / 60
        ax[0].plot(tm, s.v, "k", lw=0.8, label="measured (LG HG2)")
        ax[0].plot(tm, v_ecm, lw=0.7, label="2RC ECM (fitted)")
        for mname, lbl in (("SPM", "SPM (Chen2020)"), ("SPMe", "SPMe (Chen2020)"), ("SPMe_cal", "SPMe (4 scalars fitted)")):
            r = traces[(name, mname)]
            ax[0].plot(tm[:r["n"]], r["v"], lw=0.7, label=lbl)
        ax[0].set(ylabel="V", title=f"{name}, 25 °C")
        ax[0].legend(fontsize=7)
        ax[1].plot(tm, 1e3 * ((ocv_meas - v_ecm) - (ocv_meas - s.v)), lw=0.6, label="2RC ECM")
        for mname in ("SPMe", "SPMe_cal"):
            r = traces[(name, mname)]
            ax[1].plot(tm[:r["n"]], 1e3 * ((r["ocv"] - r["v"]) - (ocv_meas[:r["n"]] - s.v[:r["n"]])), lw=0.6, label=mname)
        ax[1].set(ylabel="overpotential error [mV]", title="dynamic error (OCV mismatch removed)")
        ax[1].legend(fontsize=7)
        ax[2].plot(tm[:r["n"]], r["neg_surf"], lw=0.8, label="neg. surface stoichiometry")
        ax[2].plot(tm[:r["n"]], r["neg_avg"], lw=0.8, label="neg. average stoichiometry")
        a2 = ax[2].twinx()
        a2.plot(tm[:r["n"]], 1e3 * r["eta_c"], "r", lw=0.6)
        a2.set_ylabel("SPMe conc. overpotential [mV]", color="r")
        ax[2].set(xlabel="time [min]", ylabel="stoichiometry")
        ax[2].legend(fontsize=7, loc="lower left")
        save(fig, OUT / f"pybamm_{name}.png")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
