"""Back-to-back comparison of the C99 implementations against the Python reference.

EKF: the same 1 Hz (current, voltage, temperature) inputs go through batt.estimators.EKF (2RC)
and c/build/ekf_replay; SOC and RC-state outputs are compared sample by sample.
  --full  : all 15 held-out LG HG2 drive cycles (needs the raw data), plus a wrong-initial-SOC run
  default : the committed 1200 s US06 snippet only (runs in CI)
BMS: results/bms/b2b/bms_vectors_py.csv inputs through batt.bms and c/build/bms_replay.

Writes results/c_b2b/summary.json (or summary_ci.json without --full).
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import bms, ecm, estimators as est, ocv as ocvmod  # noqa: E402

BUILD = ROOT / "c" / "build"
OUT = ROOT / "results" / "c_b2b"


def build():
    subprocess.run(["make", "-s", "-C", str(ROOT / "c"), "all"], check=True)


def load_model():
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    return ecm.EcmParams.load(ROOT / "results/ecm/ecm_2rc.json"), tab


def ekf_case(name, i, v, temp, q, soc0, tune, p, tab, work: Path):
    inp = work / f"{name}_in.csv"
    outp = work / f"{name}_out.csv"
    with open(inp, "w", newline="\n") as f:
        for a, b, c in zip(i, v, temp):
            f.write(f"{float(a)!r},{float(b)!r},{float(c)!r}\n")
    # parse back exactly what C will read
    arr = np.loadtxt(inp, delimiter=",", ndmin=2)
    r = subprocess.run([str(BUILD / "ekf_replay"), str(inp), str(outp), repr(float(q)), repr(tune.sigma_v),
                        repr(tune.sigma_i), repr(tune.sigma_vrc), repr(float(soc0)), repr(tune.p0_soc), "1.0"],
                       check=True, capture_output=True, text=True)
    ns_c = float(r.stderr.strip().split("ns_per_step=")[1])
    c_out = np.loadtxt(outp, delimiter=",", ndmin=2)
    f = est.EKF(p, tab, q, soc0, tune)
    py = np.empty((len(arr), 3))
    t0 = time.perf_counter()
    for k in range(len(arr)):
        f.step(float(arr[k, 0]), float(arr[k, 1]), float(arr[k, 2]), 1.0)
        py[k] = f.x            # prior for the next sample (C replay logs the same)
    us_py = 1e6 * (time.perf_counter() - t0) / len(arr)
    d = np.abs(py - c_out)
    return {"case": name, "steps": int(len(arr)), "max_abs_diff_soc": float(d[:, 0].max()),
            "max_abs_diff_v1_v": float(d[:, 1].max()), "max_abs_diff_v2_v": float(d[:, 2].max()),
            "c_ns_per_step": ns_c, "python_us_per_step": round(us_py, 1)}


def bms_compare(work: Path):
    vec = ROOT / "results/bms/b2b/bms_vectors_py.csv"
    outp = work / "bms_c_out.csv"
    subprocess.run([str(BUILD / "bms_replay"), str(vec), str(outp)], check=True, capture_output=True)
    with open(vec) as f:
        rows = list(csv.DictReader(f))
    with open(outp) as f:
        crow = list(csv.DictReader(f))
    n = 6
    prev, ctl = None, None
    mism = {"state": 0, "faults": 0, "contactors": 0, "balance": 0}
    dlim = 0.0
    for r, c in zip(rows, crow):
        if r["scenario"] != prev:
            ctl, prev = bms.Bms(bms.BmsConfig(), n), r["scenario"]
        u = bms.BmsInputs([float(r[f"v{j}"]) for j in range(n)], [float(r[f"t{j}"]) for j in range(n)],
                          float(r["current"]), float(r["v_bus"]), r["enable"] == "1", r["fault_reset"] == "1")
        y = ctl.step(u)
        mism["state"] += y.state != int(c["state"])
        mism["faults"] += y.faults != int(c["faults"])
        mism["contactors"] += (int(y.contactor_neg), int(y.contactor_pos), int(y.precharge_relay)) != \
            (int(c["c_neg"]), int(c["c_pos"]), int(c["pre"]))
        mism["balance"] += [int(b) for b in y.balance] != [int(c[f"bal{j}"]) for j in range(n)]
        dlim = max(dlim, abs(y.i_lim_dis - float(c["lim_dis"])), abs(y.i_lim_chg - float(c["lim_chg"])))
    return {"rows": len(rows), "c_rows": len(crow), "mismatches": mism, "max_abs_diff_current_limit_a": dlim,
            "scenarios": sorted({r["scenario"] for r in rows})}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    a = ap.parse_args()
    build()
    OUT.mkdir(parents=True, exist_ok=True)
    work = BUILD / "b2b"
    work.mkdir(parents=True, exist_ok=True)
    p, tab = load_model()
    sv = json.loads((ROOT / "results/ecm/summary.json").read_text())["train_mean"]["2rc_refined"]
    tune = est.Tuning(sigma_v=round(1e-3 * sv, 4))
    cases = []
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q = tab.capacity(25.0)
    cases.append(ekf_case("us06_25C_snippet", snip[:, 1], snip[:, 2], snip[:, 4], q, 1 + snip[0, 3] / q, tune, p, tab, work))
    cases.append(ekf_case("us06_25C_snippet_init_err", snip[:, 1], snip[:, 2], snip[:, 4], q, 0.6, tune, p, tab, work))
    if a.full:
        from batt import data
        for T in data.LG_TEMPS:
            for c in ("UDDS", "HWFET", "LA92", "US06"):
                s = data.resample_1hz(data.load_lg(c, T))
                if np.max(np.abs(s.i)) < 0.5:
                    continue
                q = tab.capacity(T)
                cases.append(ekf_case(f"{c}_{T}C", s.i, s.v, s.temp, q, 1 + s.ah[0] / q, tune, p, tab, work))
                if c == "UDDS":
                    cases.append(ekf_case(f"{c}_{T}C_init_err", s.i, s.v, s.temp, q, 1 + s.ah[0] / q - 0.3,
                                          tune, p, tab, work))
    res = {"compiler": subprocess.run(["gcc", "--version"], capture_output=True, text=True).stdout.splitlines()[0],
           "cflags": "-std=c99 -O2 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off",
           "ekf": {"cases": cases, "total_steps": sum(c["steps"] for c in cases),
                   "max_abs_diff_soc": max(c["max_abs_diff_soc"] for c in cases),
                   "max_abs_diff_rc_v": max(max(c["max_abs_diff_v1_v"], c["max_abs_diff_v2_v"]) for c in cases),
                   "c_ns_per_step_median": float(np.median([c["c_ns_per_step"] for c in cases])),
                   "python_us_per_step_median": float(np.median([c["python_us_per_step"] for c in cases]))},
           "bms": bms_compare(work)}
    name = "summary.json" if a.full else "summary_ci.json"
    with open(OUT / name, "w", newline="\n") as f:
        json.dump(res, f, indent=1)
        f.write("\n")
    print(json.dumps({k: v for k, v in res.items() if k != "ekf"}, indent=1))
    print(json.dumps({k: v for k, v in res["ekf"].items() if k != "cases"}, indent=1))


if __name__ == "__main__":
    main()
