"""Checks on the committed PyBaMM and Simulink comparison results (MATLAB is not run in CI)."""
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_simulink_matches_python():
    s = json.loads((ROOT / "results/matlab/summary.json").read_text())
    assert [p["name"] for p in s["products_used"]] == ["MATLAB", "Simulink"]
    assert s["licence_check"] == {"MATLAB": 1, "Simulink": 1}
    cases = {c["case"]: c for c in s["cases"]}
    assert {"us06_25C_snippet", "UDDS_25C", "US06_25C"} <= set(cases)
    for c in cases.values():
        assert c["max_abs_diff_soc"] < 1e-12
        assert c["max_abs_diff_x"] < 1e-12
        assert c["max_abs_diff_ecm_v"] < 1e-12
    assert cases["UDDS_25C"]["steps"] == 15966


def test_simulink_model_file_metadata_has_fixed_author():
    """The .slx is a zip; its core properties must not carry a local OS account name."""
    import re
    import zipfile
    with zipfile.ZipFile(ROOT / "matlab/batt_ekf_sim.slx") as z:
        core = z.read("metadata/coreProperties.xml").decode()
    assert re.findall(r"<dc:creator>(.*?)</dc:creator>", core) == ["polagoni-m"]
    assert re.findall(r"<cp:lastModifiedBy>(.*?)</cp:lastModifiedBy>", core) == ["polagoni-m"]
    # the build script pins the same author, so a rebuilt model stays clean
    assert "'Creator', 'polagoni-m', 'ModifiedByFormat', 'polagoni-m'" in \
        (ROOT / "matlab/build_model.m").read_text()


def test_pybamm_summary_and_comparison():
    s = json.loads((ROOT / "results/pybamm/summary.json").read_text())
    assert "Chen2020" in s["parameter_set"]
    for name, r in s["profiles"].items():
        # the fitted ECM beats the electrochemical models of a different cell on every profile
        assert r["ECM2RC_rmse_mv"] < min(r["SPM_rmse_mv"], r["SPMe_rmse_mv"], r["SPMe_cal_rmse_mv"])
    us06 = s["profiles"]["US06"]
    assert us06["SPMe_solved_fraction"] < 1.0            # published SPMe hits the 2.0 V cut-off
    assert us06["SPMe_max_conc_overpotential_mv"] > 100


def test_pybamm_spm_pulse_runs():
    pybamm = pytest.importorskip("pybamm")
    import sys
    sys.path.insert(0, str(ROOT / "scripts"))
    import run_pybamm
    t = np.arange(0, 120.0)
    i = np.where((t >= 10) & (t < 40), 3.0, 0.0)
    r = run_pybamm.run_pybamm("SPM", t, i, 0.6, 5.0 / 2.78)
    assert r["n"] == len(t)
    drop = r["v"][9] - r["v"][39]
    assert 0.02 < drop < 0.5
    assert np.all(r["neg_surf"][10:40] <= r["neg_avg"][10:40] + 1e-9)   # delithiation from the surface
    assert pybamm.__version__
