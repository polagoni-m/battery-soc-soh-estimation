"""Back-to-back comparison of the C99 coupled cell and limiter with the Python reference.

Plant: drive cycles (the committed US06 snippet; with --full all 15 held-out cycles, fresh and aged)
through batt.thermal.CoupledCell and c/build/thermal_replay, compared sample by sample.
Limits: every state of a SOC / temperature / ageing / polarisation grid through
batt.limits.Limiter and the C limiter. Raw data is needed for --full only.

Writes results/c_b2b/thermal_limits.json with --full, thermal_limits_ci.json without.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from batt import limits as lim, thermal as thm  # noqa: E402
from run_limits import HORIZONS, limit_config, setup  # noqa: E402

BUILD = ROOT / "c" / "build"
OUT = ROOT / "results" / "c_b2b"


def replay(args, rows, work, name):
    inp, outp = work / f"{name}_in.csv", work / f"{name}_out.csv"
    inp.write_text("".join(",".join(repr(float(x)) for x in r) + "\n" for r in rows))
    r = subprocess.run([str(BUILD / "thermal_replay"), args[0], str(inp), str(outp), *map(repr, args[1:])],
                       check=True, capture_output=True, text=True)
    return np.loadtxt(outp, delimiter=",", ndmin=2), float(r.stderr.split("ns_per_row=")[1])


def plant_case(m, name, i, q, soc0, ta, rs, work):
    p, tab, ft, th = m
    c, ns = replay(["plant", float(q), float(rs), float(soc0), float(ta), 1.0], [(x, ta) for x in i], work, name)
    r = thm.simulate_coupled(p, tab, th, i, q, soc0, ta, r_scale=rs, tab=ft)
    d = [float(np.max(np.abs(r[k] - c[:, j]))) for j, k in enumerate(("v", "soc", "temp", "heat"))]
    return {"case": name, "steps": len(i), "max_abs_diff_v": d[0], "max_abs_diff_soc": d[1],
            "max_abs_diff_temp_c": d[2], "max_abs_diff_heat_w": d[3], "c_ns_per_step": ns}


def limits_case(m, work, growth):
    p, tab, ft, th = m
    cfg = limit_config()
    rows, py = [], []
    for soh in (1.0, 0.8, 0.7):
        rs = lim.resistance_scale(soh, growth)
        for T in (0.0, 5.0, 10.0, 25.0, 40.0, 50.0, 53.0):
            q = tab.capacity(T) * soh
            L = lim.Limiter(ft, th, cfg, q, rs)
            for soc in (0.0, 0.02, 0.049, 0.06, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.97):
                for v1, v2 in ((0.0, 0.0), (0.02, 0.03), (-0.01, -0.02)):
                    for h in HORIZONS:
                        for chg in (False, True):
                            rows.append((q, rs, soc, v1, v2, T, min(T, 40.0), h, chg))
                            py.append(L.limit(lim.CellState(soc, v1, v2, T, min(T, 40.0)), h, chg))
        # 300 s holds: the temperature limit binds, so its margin is part of the comparison
        for T in (40.0, 45.0, 50.0):
            q = tab.capacity(T) * soh
            L = lim.Limiter(ft, th, cfg, q, rs)
            for soc in (0.7, 0.9):
                rows.append((q, rs, soc, 0.0, 0.0, T, T, 300.0, False))
                py.append(L.limit(lim.CellState(soc, 0.0, 0.0, T, T), 300.0))
    c, ns = replay(["limits"], rows, work, "limits")
    py = np.array(py)
    return {"states": len(rows), "max_abs_diff_current_a": float(np.max(np.abs(py[:, 0] - c[:, 0]))),
            "max_abs_diff_power_w": float(np.max(np.abs(py[:, 1] - c[:, 1]))),
            "temperature_bound": int(np.sum(py[:, 2] == lim.TEMPERATURE)),
            "binding_mismatches": int(np.sum(py[:, 2] != c[:, 2])), "c_us_per_limit_mean": round(ns / 1e3, 2)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    full = ap.parse_args().full
    subprocess.run(["make", "-s", "-C", str(ROOT / "c"), "all"], check=True)
    work = BUILD / "b2b"
    work.mkdir(parents=True, exist_ok=True)
    m = setup()
    tab = m[1]
    growth = json.loads((ROOT / "results/limits/summary.json").read_text())["ageing_oxford"]["growth_per_unit_fade"]
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q = tab.capacity(25.0)
    cases = [plant_case(m, "us06_25C_snippet", snip[:, 1], q, 1 + snip[0, 3] / q, snip[0, 4], 1.0, work)]
    if full:
        from run_thermal import TEST, load_runs
        for r in load_runs(TEST, tab):
            for soh in (1.0, 0.8):
                cases.append(plant_case(m, f"{r['c']}_{r['T']}C_soh{soh:g}", r["s"].i, r["q"], r["soc0"], r["ta"],
                                        lim.resistance_scale(soh, growth), work))
    res = {"plant": {"cases": cases, "total_steps": sum(c["steps"] for c in cases),
                     **{k: max(c[k] for c in cases) for k in cases[0] if k.startswith("max_")},
                     "c_ns_per_step_median": float(np.median([c["c_ns_per_step"] for c in cases]))},
           "limits": limits_case(m, work, growth), "timing": "host PC (x86-64), gcc -O2"}
    with open(OUT / ("thermal_limits.json" if full else "thermal_limits_ci.json"), "w", newline="\n") as f:
        json.dump(res, f, indent=1)
        f.write("\n")
    print(json.dumps({k: ({a: b for a, b in v.items() if a != "cases"} if isinstance(v, dict) else v)
                      for k, v in res.items()}, indent=1))


if __name__ == "__main__":
    main()
