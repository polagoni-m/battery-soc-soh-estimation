"""Build the co-simulation FMU, load it with FMPy and compare it with the Python reference.

  default : the committed 1200 s US06 snippet, three communication step sizes (runs in CI)
  --full  : adds full held-out US06 cycles, fresh and aged (needs the raw data)
  --external : also runs two tools from the FMI project on the same FMU, given by the environment
               variables FMUCHECK (FMU Compliance Checker) and FMUSIM (fmusim), and compares
               their output with Python

Writes results/fmu/summary.json (--full), summary_ci.json (default), external_checks.json (--external).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from batt import thermal as thm  # noqa: E402
from build_fmu import NAME, build  # noqa: E402

OUT = ROOT / "results" / "fmu"
WORK = ROOT / "c" / "build" / "fmu_run"
OUTPUTS = ("voltage", "soc", "temperature", "heat")
TOL = {"voltage": 1e-9, "soc": 1e-9, "temperature": 1e-7, "heat": 1e-7}


def python_run(m, i, ta, q, soc0, temp0, rs, h, max_dt=1.0):
    """Reference with the FMU's convention: outputs after each communication step, input still held."""
    p, tab, ft, th = m
    n = max(1, int(np.ceil(h / max_dt - 1e-6)))
    cell = thm.CoupledCell(p, tab, th, q, soc0, ta, t0=temp0, dt=h / n, r_scale=rs, tab=ft)
    out = np.empty((len(i), 4))
    for k, x in enumerate(i):
        for _ in range(n):
            cell.step(float(x))
        out[k] = cell.terminal(float(x)), cell.soc, cell.temp, cell.heat
    return out


def fmu_run(fmu, i, ta, q, soc0, temp0, rs, h):
    from fmpy import extract, read_model_description
    from fmpy.fmi2 import FMU2Slave
    md = read_model_description(fmu)
    vr = {v.name: v.valueReference for v in md.modelVariables}
    f = FMU2Slave(guid=md.guid, unzipDirectory=extract(fmu, unzipdir=str(WORK / "unz")),
                  modelIdentifier=md.coSimulation.modelIdentifier, instanceName="cell")
    f.instantiate()
    f.setupExperiment(startTime=0.0)
    f.setReal([vr[k] for k in ("t_ambient", "capacity_ah", "soc0", "temp0", "r_scale")], [ta, q, soc0, temp0, rs])
    f.enterInitializationMode()
    f.exitInitializationMode()
    out = np.empty((len(i), 4))
    for k, x in enumerate(i):
        f.setReal([vr["current"]], [float(x)])
        f.doStep(currentCommunicationPoint=k * h, communicationStepSize=h)
        out[k] = f.getReal([vr[n] for n in OUTPUTS])
    f.terminate()
    f.freeInstance()
    return out


def compare(name, a, b):
    return {"case": name, "steps": len(a), **{f"max_abs_diff_{n}": float(np.max(np.abs(a[:, j] - b[:, j])))
                                              for j, n in enumerate(OUTPUTS)}}


def external(fmu, i, ta, m):
    """Run fmuCheck and fmusim with the FMU's default parameters; compare every communication point."""
    WORK.mkdir(parents=True, exist_ok=True)
    inp = WORK / "in.csv"
    n = len(i)
    with open(inp, "w", newline="\n") as f:
        f.write("time,current,t_ambient\n" + "".join(f"{k},{float(x)!r},{ta!r}\n" for k, x in enumerate(i)))
    ref = python_run(m, i, ta, 2.778222, 1.0, 25.0, 1.0, 1.0)
    res = {}
    for name, exe, args in (("fmuCheck", os.environ["FMUCHECK"], ["-k", "cs", "-h", "1", "-n", str(n), "-s", str(n - 1), "-c", ",", "-i", "{in}", "-o", "{out}", "{fmu}"]),
                            ("fmusim", os.environ["FMUSIM"], ["simulate", "--output-interval", "1", "--stop-time", str(n - 1),
                                                              "--input-file", "{in}", "--output-file", "{out}", "{fmu}"])):
        out = WORK / f"{name}_out.csv"
        out.unlink(missing_ok=True)
        cmd = [exe] + [a.format(**{"in": inp, "out": out, "fmu": fmu}) for a in args]
        r = subprocess.run(cmd, capture_output=True, text=True)
        log = r.stdout + r.stderr
        rows = list(csv.DictReader(open(out)))
        t = np.array([float(x["time"]) for x in rows])
        y = np.array([[float(x[k]) for k in OUTPUTS] for x in rows])
        # row at time k holds the outputs after step k-1; voltage may be read before or after the next input is set
        k = np.round(t).astype(int)
        use = k >= 1
        d = {o: float(np.max(np.abs(y[use, j] - ref[k[use] - 1, j]))) for j, o in enumerate(OUTPUTS) if o != "voltage"}
        ver = subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip() if name == "fmusim" else \
            (re.search(r"FMI compliance checker ([\w.]+)", log) or [None, "2.0.4"])[1]
        res[name] = {"version": ver, "exit_code": r.returncode, "rows": len(rows), "points_compared": int(use.sum()),
                     "warnings_and_errors_logged": len(re.findall(r"\[(?:WARNING|ERROR|FATAL)\]", log)),
                     "max_abs_diff_vs_python": d}
        if name == "fmuCheck":
            res[name]["checker_summary"] = re.findall(r"\d+ (?:Warning|Error)\(s\)", log)
        # voltage: compare against both conventions and report the matching one
        va = ref[k[use] - 1, 0]
        p, tab, ft, th = m
        cell = thm.CoupledCell(p, tab, th, 2.778222, 1.0, ta, t0=25.0, tab=ft)
        vb = np.empty(n)
        for q, x in enumerate(i):
            vb[q] = cell.terminal(float(x))
            cell.step(float(x))
        da, db = float(np.max(np.abs(y[use, 0] - va))), float(np.max(np.abs(y[use, 0] - vb[k[use]])))
        res[name]["max_abs_diff_vs_python"]["voltage"] = min(da, db)
        res[name]["voltage_read"] = "after the step, previous input" if da <= db else "with the new input"
    v = subprocess.run([os.environ["FMUSIM"], "validate", str(fmu)], capture_output=True, text=True)
    res["fmusim_validate"] = {"exit_code": v.returncode, "output": (v.stdout + v.stderr).replace(str(fmu), f"{NAME}.fmu").strip()}
    return res


def main():
    from fmpy import __version__ as fmpy_version
    from fmpy.validation import validate_fmu
    from run_limits import setup
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--external", action="store_true")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    fmu = str(build())
    m = setup()
    tab = m[1]
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q, i, ta = tab.capacity(25.0), snip[:, 1], float(snip[0, 4])
    soc0 = float(1 + snip[0, 3] / q)
    cases = []
    for h in (1.0, 0.1, 10.0):
        args = (i, ta, q, soc0, ta, 1.0, h)
        cases.append(compare(f"us06_25C_snippet_step_{h:g}s", fmu_run(fmu, *args), python_run(m, *args)))
    if a.full:
        from run_thermal import load_runs
        g = json.loads((ROOT / "results/limits/summary.json").read_text())["ageing_oxford"]["scale_at_soh_0p8"]
        for r in load_runs(("US06",), tab):
            for nm, rs, qs in (("fresh", 1.0, 1.0), ("aged_soh0.8", g, 0.8)):
                args = (r["s"].i, r["ta"], r["q"] * qs, r["soc0"], r["ta"], rs, 1.0)
                cases.append(compare(f"US06_{r['T']}C_{nm}", fmu_run(fmu, *args), python_run(m, *args)))
    res = {"fmu": f"{NAME}.fmu", "fmi_version": "2.0", "type": "co-simulation", "platform": "linux64",
           "fmpy_version": fmpy_version, "fmpy_validation_problems": validate_fmu(fmu), "cases": cases,
           "total_steps": sum(c["steps"] for c in cases),
           **{f"max_abs_diff_{n}": max(c[f"max_abs_diff_{n}"] for c in cases) for n in OUTPUTS}}
    with open(OUT / ("summary.json" if a.full else "summary_ci.json"), "w", newline="\n") as f:
        json.dump(res, f, indent=1)
        f.write("\n")
    print(json.dumps({k: v for k, v in res.items() if k != "cases"}, indent=1))
    if a.external:
        ex = external(fmu, i, 25.0, m)
        with open(OUT / "external_checks.json", "w", newline="\n") as f:
            json.dump(ex, f, indent=1)
            f.write("\n")
        print(json.dumps(ex, indent=1))


if __name__ == "__main__":
    main()
