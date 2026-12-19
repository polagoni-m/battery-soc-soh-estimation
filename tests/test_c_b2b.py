"""Build the C99 code with gcc and compare it with the Python reference on the same inputs."""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

pytestmark = pytest.mark.skipif(shutil.which("gcc") is None or shutil.which("make") is None,
                                reason="needs gcc + make")


@pytest.fixture(scope="module")
def b2b():
    import run_c_b2b
    run_c_b2b.build()
    return run_c_b2b


def test_c_unit_tests_pass():
    r = subprocess.run(["make", "-s", "-C", str(ROOT / "c"), "test"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "ALL C UNIT TESTS PASSED" in r.stdout


def test_generated_tables_match_committed_model(tmp_path):
    hdr = (ROOT / "c/include/cell_tables.h").read_text()
    p = json.loads((ROOT / "results/ecm/ecm_2rc.json").read_text())
    assert repr(float(p["r0"][2][10])) in hdr


@pytest.mark.parametrize("soc0", [None, 0.6])
def test_ekf_c_matches_python_on_lg_snippet(b2b, tmp_path, soc0):
    p, tab = b2b.load_model()
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q = tab.capacity(25.0)
    from batt import estimators as est
    r = b2b.ekf_case("t", snip[:, 1], snip[:, 2], snip[:, 4], q, soc0 or 1 + snip[0, 3] / q,
                     est.Tuning(sigma_v=0.0142), p, tab, tmp_path)
    assert r["steps"] == 1200
    assert r["max_abs_diff_soc"] < 1e-12
    assert max(r["max_abs_diff_v1_v"], r["max_abs_diff_v2_v"]) < 1e-12


def test_bms_c_matches_python_on_all_scenario_vectors(b2b, tmp_path):
    r = b2b.bms_compare(tmp_path)
    assert r["rows"] == r["c_rows"] > 10000
    assert r["mismatches"] == {"state": 0, "faults": 0, "contactors": 0, "balance": 0}
    assert r["max_abs_diff_current_limit_a"] < 1e-12


def test_committed_full_b2b_result():
    s = json.loads((ROOT / "results/c_b2b/summary.json").read_text())
    assert s["ekf"]["max_abs_diff_soc"] < 1e-12
    assert s["ekf"]["total_steps"] > 150000
    assert s["bms"]["mismatches"] == {"state": 0, "faults": 0, "contactors": 0, "balance": 0}
