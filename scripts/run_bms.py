"""BMS logic exercised on a simulated 6-series pack of LG HG2-like cells (2RC models from
results/ecm with cell-to-cell spread). Simulation only.

Scenarios at a 100 ms task rate: start-up + drive, precharge failure, over-charge (OV),
over-current spikes (OC) + fault reset, over-temperature ramp (OT). A balancing study at a 1 s
task rate compares 3 charge/rest/discharge cycles with and without passive balancing.

Every BMS input/output sample of the 100 ms scenarios is written to results/bms/b2b/ so the C
implementation can be replayed on exactly the same inputs (scripts/run_c_b2b.py).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import bms, ecm, ocv as ocvmod  # noqa: E402
from batt.pack import Pack, PackConfig  # noqa: E402
from batt.plotting import plt, save  # noqa: E402

OUT = ROOT / "results" / "bms"
ECM = ROOT / "results" / "ecm"
N = 6


def load_models():
    d = json.loads((ECM / "ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    return ecm.EcmParams.load(ECM / "ecm_2rc.json"), tab


def make_pack(p, tab, rng, soc0, cfg=None, t_amb=25.0):
    q = tab.capacity(25.0) * (1 + 0.015 * rng.standard_normal(N))
    rs = 1 + 0.05 * rng.standard_normal(N)
    return Pack(p, tab, cfg or PackConfig(n=N), q, rs, soc0, t_amb)


def run_scenario(name, pack, ctl, n_steps, cmd, log, t_amb_fn=None):
    """cmd(k) -> (enable, fault_reset, requested current). The request only flows while the
    main contactor is closed. Returns a per-sample history."""
    out = None
    hist = []
    dt = ctl.cfg.dt
    for k in range(n_steps):
        en, rst, i_req = cmd(k)
        if t_amb_fn is not None:
            pack.t_amb = t_amb_fn(k * dt)
        cur = float(i_req) if (out is not None and out.contactor_pos) else 0.0
        u = bms.BmsInputs([float(x) for x in pack.v_cell], [float(x) for x in pack.temp], cur,
                          float(pack.v_bus), bool(en), bool(rst))
        out = ctl.step(u)
        log.append([name, k] + u.v_cell + u.t_cell + [u.current, u.v_bus, int(en), int(rst)]
                   + [out.state, out.faults, int(out.contactor_neg), int(out.contactor_pos),
                      int(out.precharge_relay), out.i_lim_dis, out.i_lim_chg]
                   + [int(b) for b in out.balance])
        i_act = u.current if out.contactor_pos else 0.0
        pack.step(i_act, out.balance, out.precharge_relay, out.contactor_pos, dt)
        hist.append({"t": round(k * dt, 3), "state": out.state, "faults": out.faults, "i": i_act,
                     "vmax": max(u.v_cell), "vmin": min(u.v_cell), "tmax": max(u.t_cell),
                     "lim_dis": out.i_lim_dis, "lim_chg": out.i_lim_chg, "v_bus": u.v_bus})
    return hist


def first(hist, pred):
    for h in hist:
        if pred(h):
            return h["t"]
    return None


def balancing_study(p, tab, rng):
    res, traces = {}, {}
    soc0 = 0.5 + rng.uniform(0.0, 0.08, N)
    q_cells = tab.capacity(25.0) * (1 + 0.015 * rng.standard_normal(N))
    r_cells = 1 + 0.05 * rng.standard_normal(N)
    for mode in ("balancing_on", "balancing_off"):
        pk = Pack(p, tab, PackConfig(n=N), q_cells, r_cells, soc0)
        cfg = bms.BmsConfig(dt=1.0, n_ov=1, n_uv=1, n_ot=1, n_oc=1, n_ut=1)
        if mode == "balancing_off":
            cfg.bal_v_min = 99.0
        ctl = bms.Bms(cfg, N)
        phase, t_phase, cyc, ah = "charge", 0.0, 0, 0.0
        spreads, delivered, tr = [], [], []
        out = None
        for k in range(int(3 * 8 * 3600)):
            cur = 0.0
            if out is not None and out.contactor_pos:
                if phase == "charge":
                    cur = -min(3.0, out.i_lim_chg)
                elif phase == "discharge":
                    cur = min(3.0, out.i_lim_dis)
            u = bms.BmsInputs([float(x) for x in pk.v_cell], [float(x) for x in pk.temp], cur,
                              float(pk.v_bus), True)
            out = ctl.step(u)
            pk.step(cur if out.contactor_pos else 0.0, out.balance, out.precharge_relay, out.contactor_pos, 1.0)
            t_phase += 1.0
            if phase == "discharge":
                ah += cur / 3600.0
            if phase == "charge" and t_phase > 60 and out.i_lim_chg < 0.05:
                phase, t_phase = "rest", 0.0
            elif phase == "rest" and t_phase >= 2 * 3600:
                spreads.append(float(np.ptp(pk.soc)))
                phase, t_phase, ah = "discharge", 0.0, 0.0
            elif phase == "discharge" and t_phase > 60 and out.i_lim_dis < 0.05:
                delivered.append(ah)
                cyc += 1
                phase, t_phase = "charge", 0.0
                if cyc == 3:
                    break
            if k % 60 == 0:
                tr.append((k / 3600.0, float(np.ptp(pk.soc)), int(sum(out.balance))))
        res[mode] = {"soc_spread_after_each_charge_and_rest_pct": [round(100 * s, 2) for s in spreads],
                     "discharge_ah_per_cycle": [round(a, 4) for a in delivered],
                     "faults": ctl.faults}
        traces[mode] = np.array(tr)
    res["cells"] = {"q_ah": np.round(q_cells, 4).tolist(), "r_scale": np.round(r_cells, 4).tolist(),
                    "soc0": np.round(soc0, 4).tolist(), "soc_spread_initial_pct": round(100 * float(np.ptp(soc0)), 2),
                    "r_bleed_ohm": PackConfig().r_bleed}
    return res, traces


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "b2b").mkdir(exist_ok=True)
    p, tab = load_models()
    rng = np.random.default_rng(7)
    log, res = [], {}
    drive = np.loadtxt(ROOT / "data" / "derived" / "lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    i_drive = drive[:, 1]

    # A. start-up + 600 s of the US06 current profile (from the LG data, 1 Hz held over 100 ms)
    ctl = bms.Bms(bms.BmsConfig(), N)
    h = run_scenario("startup_drive", make_pack(p, tab, rng, np.full(N, 0.9)), ctl, 6000,
                     lambda k: (k >= 10, False, float(i_drive[min(k // 10, len(i_drive) - 1)])), log)
    t_run = first(h, lambda x: x["state"] == bms.RUN)
    res["startup_drive"] = {"precharge_s": round(t_run - 1.0, 2), "faults": h[-1]["faults"],
                            "final_state": bms.STATE_NAMES[h[-1]["state"]],
                            "min_lim_dis_a_in_run": round(min(x["lim_dis"] for x in h if x["state"] == bms.RUN), 2)}
    hist_drive = h

    # B. precharge failure (open precharge resistor: bus voltage never rises)
    ctl = bms.Bms(bms.BmsConfig(), N)
    h = run_scenario("precharge_fail", make_pack(p, tab, rng, np.full(N, 0.9), PackConfig(n=N, r_pre=1e12)),
                     ctl, 60, lambda k: (k >= 10, False, 0.0), log)
    res["precharge_fail"] = {"fault_after_enable_s": round(first(h, lambda x: x["faults"]) - 1.0, 2),
                             "faults": [bms.FAULT_NAMES[b] for b in bms.FAULT_NAMES if h[-1]["faults"] & b]}

    # C. over-charge: charger ignores the BMS charge limit and pushes 4 A from ~97 % SOC
    ctl = bms.Bms(bms.BmsConfig(), N)
    h = run_scenario("overcharge", make_pack(p, tab, rng, 0.97 + rng.uniform(0, 0.02, N)), ctl, 3000,
                     lambda k: (True, False, -4.0), log)
    t_cross = first(h, lambda x: x["vmax"] > ctl.cfg.v_ov)
    t_fault = first(h, lambda x: x["faults"] & bms.F_OV)
    res["overcharge"] = {"first_cell_above_ov_s": t_cross, "ov_fault_s": t_fault,
                         "detect_latency_s": round(t_fault - t_cross, 2) if t_fault and t_cross else None,
                         "charge_limit_at_cross_a": round([x["lim_chg"] for x in h if x["t"] == t_cross][0], 3) if t_cross else None,
                         "max_cell_v": round(max(x["vmax"] for x in h), 4),
                         "final_state": bms.STATE_NAMES[h[-1]["state"]]}
    hist_ov = h

    # D. over-current: 30 A for 0.2 s (must NOT trip), then 30 A for 0.6 s (must trip); reset
    def oc_cmd(k):
        i = 30.0 if (50 <= k < 52) or (80 <= k < 86) else 5.0
        return (k < 110, k >= 120, i)
    ctl = bms.Bms(bms.BmsConfig(), N)
    h = run_scenario("overcurrent_reset", make_pack(p, tab, rng, np.full(N, 0.8)), ctl, 150, oc_cmd, log)
    t_f = first(h, lambda x: x["faults"] & bms.F_OC_DIS)
    res["overcurrent"] = {"short_spike_0p2s_tripped": any(x["faults"] for x in h if x["t"] < 7.9),
                          "long_spike_fault_after_onset_s": round(t_f - 8.0, 2) if t_f is not None else None,
                          "state_after_reset": bms.STATE_NAMES[h[-1]["state"]], "faults_after_reset": h[-1]["faults"]}

    # E. over-temperature: ambient ramps 25 -> 85 degC over 900 s with a 6 A discharge request
    ctl = bms.Bms(bms.BmsConfig(), N)
    h = run_scenario("overtemp", make_pack(p, tab, rng, np.full(N, 0.9)), ctl, 9000,
                     lambda k: (True, False, 6.0), log, t_amb_fn=lambda t: 25.0 + 60.0 * min(t / 900.0, 1.0))
    t_der = first(h, lambda x: x["state"] == bms.RUN and x["tmax"] > ctl.cfg.t_derate_start)
    t_cross = first(h, lambda x: x["tmax"] > ctl.cfg.t_ot)
    t_ot = first(h, lambda x: x["faults"] & bms.F_OT)
    res["overtemp"] = {"derating_starts_s": t_der, "first_cell_above_ot_s": t_cross, "ot_fault_s": t_ot,
                       "detect_latency_s": round(t_ot - t_cross, 2) if t_ot and t_cross else None}
    hist_ot = h

    hdr = (["scenario", "k"] + [f"v{j}" for j in range(N)] + [f"t{j}" for j in range(N)]
           + ["current", "v_bus", "enable", "fault_reset", "state", "faults", "c_neg", "c_pos", "pre",
              "lim_dis", "lim_chg"] + [f"bal{j}" for j in range(N)])
    with open(OUT / "b2b" / "bms_vectors_py.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(hdr)
        for r in log:
            w.writerow([f"{x:.7g}" if isinstance(x, float) else x for x in r])
    res["b2b_vector_rows"] = len(log)

    bal, traces = balancing_study(p, tab, rng)
    res["balancing"] = bal
    with open(OUT / "summary.json", "w", newline="\n") as f:
        json.dump(res, f, indent=1)
        f.write("\n")

    fig, ax = plt.subplots(2, 2, figsize=(12, 6.5))
    t = [x["t"] for x in hist_drive]
    ax[0, 0].plot(t, [x["i"] for x in hist_drive], lw=0.5, label="pack current")
    ax[0, 0].plot(t, [x["lim_dis"] for x in hist_drive], lw=1, label="discharge limit")
    ax[0, 0].plot(t, [-x["lim_chg"] for x in hist_drive], lw=1, label="-charge limit")
    ax[0, 0].set(xlabel="t [s]", ylabel="A", title="Start-up + US06 current profile")
    ax[0, 0].legend(fontsize=7)
    t = [x["t"] for x in hist_ov]
    ax[0, 1].plot(t, [x["vmax"] for x in hist_ov], label="max cell V")
    ax[0, 1].axhline(4.25, color="r", ls="--", lw=0.8, label="OV threshold")
    ax2 = ax[0, 1].twinx()
    ax2.step(t, [x["state"] for x in hist_ov], "k", lw=0.8, where="post")
    ax2.set_yticks(list(bms.STATE_NAMES), list(bms.STATE_NAMES.values()), fontsize=7)
    ax[0, 1].set(xlabel="t [s]", ylabel="V", title="Over-charge at 4 A (charger ignores limit)")
    ax[0, 1].legend(fontsize=7, loc="lower right")
    t = [x["t"] for x in hist_ot]
    ax[1, 0].plot(t, [x["tmax"] for x in hist_ot], label="max cell T")
    ax3 = ax[1, 0].twinx()
    ax3.plot(t, [x["lim_dis"] for x in hist_ot], "g", lw=0.8)
    ax3.set_ylabel("discharge limit [A]", color="g")
    ax[1, 0].axhline(60, color="r", ls="--", lw=0.8)
    ax[1, 0].set(xlabel="t [s]", ylabel="°C", title="Ambient ramp: derating, then OT fault")
    for mode in ("balancing_on", "balancing_off"):
        tr = traces[mode]
        ax[1, 1].plot(tr[:, 0], 100 * tr[:, 1], label=mode)
    ax[1, 1].set(xlabel="t [h]", ylabel="SOC spread max-min [%]", title="Passive balancing, 6 cells, 33 Ω bleed")
    ax[1, 1].legend(fontsize=7)
    save(fig, OUT / "bms_scenarios.png")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
