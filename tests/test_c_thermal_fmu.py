"""C99 coupled cell, limiter and FMU against the Python reference (committed inputs, no raw data)."""
import json
import platform
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
needs_gcc = pytest.mark.skipif(shutil.which("gcc") is None or shutil.which("make") is None, reason="needs gcc + make")


@pytest.fixture(scope="module")
def b2b():
    import run_c_thermal_b2b as r
    subprocess.run(["make", "-s", "-C", str(ROOT / "c"), "all"], check=True)
    return r, r.setup()


@pytest.fixture(scope="module")
def snippet(b2b):
    s = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q = b2b[1][1].capacity(25.0)
    return s[:, 1], q, float(1 + s[0, 3] / q), float(s[0, 4])


def test_thermal_header_matches_results(tmp_path):
    before = (ROOT / "c/include/thermal_params.h").read_text(), (ROOT / "c/include/cell_tables.h").read_text()
    import gen_c_tables
    gen_c_tables.main()
    assert before == ((ROOT / "c/include/thermal_params.h").read_text(), (ROOT / "c/include/cell_tables.h").read_text())


def test_python_limiter_uses_the_same_settings():
    from batt.limits import LimitConfig
    from run_limits import limit_config
    c, d = limit_config(), LimitConfig()
    assert c.t_margin == d.t_margin and len(c.chg_c_rate) == 21


@needs_gcc
@pytest.mark.parametrize("rs", [1.0, 1.7])
def test_c_plant_matches_python(b2b, snippet, tmp_path, rs):
    r, m = b2b
    i, q, soc0, ta = snippet
    c = r.plant_case(m, "t", i, q, soc0, ta, rs, tmp_path)
    assert c["steps"] == 1200 and c["max_abs_diff_v"] < 1e-12 and c["max_abs_diff_soc"] < 1e-12
    assert c["max_abs_diff_temp_c"] < 1e-11 and c["max_abs_diff_heat_w"] < 1e-11


@needs_gcc
def test_comparison_detects_a_parameter_change(b2b, snippet, tmp_path):
    """The comparison is able to fail: a 0.1 % resistance change is visible in every output it affects."""
    r, m = b2b
    i, q, soc0, ta = snippet
    c, _ = r.replay(["plant", float(q), 1.001, soc0, ta, 1.0], [(x, ta) for x in i], tmp_path, "t")
    py = r.thm.simulate_coupled(m[0], m[1], m[3], i, q, soc0, ta, tab=m[2])
    assert np.max(np.abs(py["v"] - c[:, 0])) > 1e-5 and np.max(np.abs(py["temp"] - c[:, 2])) > 1e-5


@needs_gcc
def test_c_limits_match_python(b2b, tmp_path):
    r, m = b2b
    s = r.limits_case(m, tmp_path, 3.62)
    assert s["states"] == 4176 and s["binding_mismatches"] == 0 and s["temperature_bound"] >= 6
    assert s["max_abs_diff_current_a"] < 1e-6 and s["max_abs_diff_power_w"] < 1e-5


@needs_gcc
@pytest.mark.skipif(platform.system() != "Linux" or platform.machine() != "x86_64", reason="linux64 FMU")
def test_fmu_validates_and_matches_python(b2b, snippet):
    from fmpy.validation import validate_fmu
    import run_fmu
    run_fmu.WORK.mkdir(parents=True, exist_ok=True)
    fmu = str(run_fmu.build())
    assert validate_fmu(fmu) == []
    i, q, soc0, ta = snippet
    for h in (1.0, 0.1, 10.0):
        a = (i, ta, q, soc0, ta, 1.3, h)
        c = run_fmu.compare("t", run_fmu.fmu_run(fmu, *a), run_fmu.python_run(b2b[1], *a))
        for k, tol in run_fmu.TOL.items():
            assert c[f"max_abs_diff_{k}"] < tol
    with zipfile.ZipFile(fmu) as z:
        blob = b"".join(z.read(n) for n in z.namelist())
    assert b"/home/" not in blob and b"/mnt/" not in blob and str(ROOT).encode() not in blob


def test_committed_fmu_and_c_results():
    s = json.loads((ROOT / "results/c_b2b/thermal_limits.json").read_text())
    assert len(s["plant"]["cases"]) == 31 and s["plant"]["max_abs_diff_temp_c"] < 1e-9
    assert s["limits"]["binding_mismatches"] == 0
    f = json.loads((ROOT / "results/fmu/summary.json").read_text())
    assert f["fmpy_validation_problems"] == [] and max(f[f"max_abs_diff_{k}"] for k in ("voltage", "soc", "temperature")) < 1e-9
    e = json.loads((ROOT / "results/fmu/external_checks.json").read_text())
    for t in ("fmuCheck", "fmusim"):
        assert e[t]["exit_code"] == 0 and e[t]["rows"] == 1200 and max(e[t]["max_abs_diff_vs_python"].values()) < 1e-9
