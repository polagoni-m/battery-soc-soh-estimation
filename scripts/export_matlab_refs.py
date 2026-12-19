"""Export inputs and Python reference outputs for the Simulink comparison
(matlab/run_simulink_b2b.m). Files go to matlab/work/ (not committed).

Per case: <name>_in.csv = current, voltage, temperature (1 Hz);
<name>_py.csv = EKF posterior SOC, EKF state after predict (3), open-loop 2RC ECM voltage.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from batt import data, ecm, estimators as est, ocv as ocvmod  # noqa: E402

WORK = ROOT / "matlab" / "work"


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    p = ecm.EcmParams.load(ROOT / "results/ecm/ecm_2rc.json")
    sv = round(1e-3 * json.loads((ROOT / "results/ecm/summary.json").read_text())["train_mean"]["2rc_refined"], 4)
    tune = est.Tuning(sigma_v=sv)
    q25 = tab.capacity(25.0)
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    cases = [("us06_25C_snippet", snip[:, 1], snip[:, 2], snip[:, 4], 1 + snip[0, 3] / q25, 1 + snip[0, 3] / q25),
             ("us06_25C_snippet_init_err", snip[:, 1], snip[:, 2], snip[:, 4], 0.6, 1 + snip[0, 3] / q25)]
    if data.lg_available():
        for c in ("UDDS", "US06"):
            s = data.resample_1hz(data.load_lg(c, 25))
            s0 = 1 + s.ah[0] / q25
            cases.append((f"{c}_25C", s.i, s.v, s.temp, s0, s0))
    meta = []
    for name, i, v, T, soc0, soc0_plant in cases:
        i, v, T = (np.asarray(x, float) for x in (i, v, T))
        np.savetxt(WORK / f"{name}_in.csv", np.c_[i, v, T], delimiter=",", fmt="%.17g")
        f = est.EKF(p, tab, q25, float(soc0), tune)
        out = np.empty((len(i), 5))
        for k in range(len(i)):
            out[k, 0] = f.step(i[k], v[k], T[k], 1.0)
            out[k, 1:4] = f.x
        out[:, 4] = ecm.simulate(p, tab, i, 1.0, T, float(soc0_plant), q25)[0]
        np.savetxt(WORK / f"{name}_py.csv", out, delimiter=",", fmt="%.17g")
        meta.append({"name": name, "q_ah": q25, "sigma_v": tune.sigma_v, "sigma_i": tune.sigma_i,
                     "sigma_vrc": tune.sigma_vrc, "soc0": float(soc0), "p0_soc": tune.p0_soc,
                     "soc0_plant": float(soc0_plant)})
    (WORK / "cases.json").write_text(json.dumps(meta, indent=1) + "\n")
    print([m["name"] for m in meta])


if __name__ == "__main__":
    main()
