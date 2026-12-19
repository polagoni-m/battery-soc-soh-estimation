import json
from pathlib import Path

import numpy as np
import pytest

from batt import ecm, ocv as ocvmod

ROOT = Path(__file__).resolve().parents[1]


def synthetic_ocv(soc):
    return 3.0 + 1.1 * soc - 0.25 * np.exp(-20 * soc) + 0.1 * soc ** 3


def make_table(f=synthetic_ocv, temps=(0.0, 25.0), q=(2.6, 2.8)):
    s = ocvmod.SOC_GRID.copy()
    return ocvmod.OcvTable(np.array(temps), s, np.array([f(s) for _ in temps]), np.array(q))


# ----------------------------------------------------------------- OCV
def test_c20_branch_average_cancels_symmetric_ir_drop():
    soc = np.linspace(1, 0, 2000)
    q = 2.8
    ir = 0.02
    # discharge then charge at C/20 with a symmetric ohmic offset
    t = np.arange(4000.0)
    i = np.concatenate([np.full(2000, 0.15), np.full(2000, -0.15)])
    f = lambda x: synthetic_ocv(x) - 0.1  # noqa: E731  (keeps the CC charge below 4.195 V)
    v = np.concatenate([f(soc) - ir, f(soc[::-1]) + ir])
    ah = np.concatenate([-(1 - soc) * q, -q + soc[::-1] * q])
    v[-1] = 4.2  # the charge reaches its end voltage on the last sample
    sd, vd, sc, vc, qd = ocvmod.branches_from_c20(t, i, v, ah)
    avg, _, _ = ocvmod.average_branches(sd, vd, sc, vc)
    m = (ocvmod.SOC_GRID > 0.05) & (ocvmod.SOC_GRID < 0.95)
    assert qd == pytest.approx(q, rel=1e-3)
    assert np.max(np.abs(avg[m] - f(ocvmod.SOC_GRID[m]))) < 2e-3


def test_parametric_fit_recovers_combined_model():
    k_true = np.array([3.4, -0.002, 0.7, 0.05, -0.03])
    s = np.linspace(0, 1, 201)
    v = ocvmod.eval_parametric(k_true, s)
    k, rmse = ocvmod.fit_parametric(s, v, "combined", soc_range=(0.0, 1.0))
    assert rmse < 1e-9
    assert np.allclose(k, k_true, atol=1e-6)


def test_table_interpolation_slope_and_temperature():
    tab = ocvmod.OcvTable(np.array([0.0, 20.0]), ocvmod.SOC_GRID,
                          np.array([synthetic_ocv(ocvmod.SOC_GRID), synthetic_ocv(ocvmod.SOC_GRID) + 0.02]),
                          np.array([2.0, 3.0]))
    assert tab(0.5, 10.0) == pytest.approx(synthetic_ocv(0.5) + 0.01, abs=1e-4)
    assert tab.docv(0.5, 0.0) == pytest.approx(1.1 + 0.3 * 0.25, rel=1e-2)
    assert tab.capacity(5.0) == pytest.approx(2.25)


def test_rest_point_correction_passes_through_points():
    tab = make_table()
    sp = np.array([0.2, 0.5, 0.8])
    off = np.array([-0.01, 0.004, -0.002])
    new = tab.corrected({0.0: (sp, off), 25.0: (sp, off)})
    assert np.allclose(new(sp, 25.0) - tab(sp, 25.0), off, atol=1e-9)


def test_committed_ocv_table_is_monotone_and_matches_derived_csv():
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    ocv = np.array(d["ocv"])
    assert np.all(np.diff(ocv, axis=1) >= 0)
    csv = np.loadtxt(ROOT / "data/derived/lg_hg2_ocv.csv", delimiter=",", skiprows=1)
    assert np.allclose(csv[:, 1:].T, ocv, atol=1e-5)
    assert 3.0 < ocv[:, 100].mean() < 3.9


# ----------------------------------------------------------------- ECM
def test_simulation_matches_analytic_step_response():
    r0, r, tau = 0.02, [0.01, 0.015], [5.0, 200.0]
    p = ecm.EcmParams.constant(r0, r, tau)
    flat = make_table(lambda s: np.full_like(s, 3.7))
    n, i_step = 1500, 3.0
    v, soc, _ = ecm.simulate(p, flat, np.full(n, i_step), 1.0, 25.0, 0.8, 1e9)
    t = np.arange(n, dtype=float)  # v[k] is evaluated with the RC states after k steps
    expect = 3.7 + ecm.step_response(r0, r, tau, i_step, t)
    assert np.max(np.abs(v - expect)) < 1e-12


def test_soc_coulomb_counting_in_model():
    p = ecm.EcmParams.constant(0.01, [0.01], [10.0])
    _, soc, _ = ecm.simulate(p, make_table(), np.full(3600, 2.8), 1.0, 25.0, 1.0, 2.8)
    assert soc[-1] == pytest.approx(1.0 - 3599 / 3600, abs=1e-12)


def test_lookup_is_bilinear_and_clamped():
    p = ecm.EcmParams.constant(0.02, [0.01], [10.0], temps=(0.0, 40.0), soc=(0.0, 1.0))
    p.r0[1, :] = 0.01
    r0, r, tau = p.lookup(0.3, 20.0)
    assert r0 == pytest.approx(0.015)
    assert p.lookup(0.3, -30.0)[0] == pytest.approx(0.02)
    assert p.lookup(0.3, 90.0)[0] == pytest.approx(0.01)


def test_hppc_window_fit_recovers_known_parameters():
    """Synthetic HPPC-like window generated with a known 2RC model; the fit recovers it."""
    true = np.array([0.021, 0.006, 4.0, 0.012, 150.0])
    h = 0.1
    t = np.arange(0, 1500, h)
    i = np.zeros_like(t)
    for start, amp in ((30, 3.0), (80, -1.5), (700, 6.0), (750, -3.0)):
        i[(t >= start) & (t < start + 10)] = amp
    q = 2.8
    soc = 0.6 - np.concatenate([[0], np.cumsum(i[:-1])]) * h / 3600 / q
    tab = make_table()
    w = ecm.PulseWindow(t, i, np.zeros_like(t), soc, 25.0)
    tg, ig, idx = ecm._grid(w, h)
    w.v = ecm.window_model(true, 2, ig, idx, tab(soc, 25.0), h)
    theta, rmse, off = ecm.fit_window(w, tab, 2)
    assert rmse < 1e-4
    assert abs(off) < 1e-6
    assert np.allclose(theta, true, rtol=0.05)


def test_params_json_roundtrip(tmp_path):
    p = ecm.EcmParams.constant(0.02, [0.01, 0.02], [3.0, 100.0])
    p.save(tmp_path / "p.json")
    q = ecm.EcmParams.load(tmp_path / "p.json")
    assert q.n_rc == 2 and np.allclose(q.tau, p.tau) and np.allclose(q.r0, p.r0)


def test_committed_validation_summary_matches_csv():
    s = json.loads((ROOT / "results/ecm/summary.json").read_text())
    import csv
    rows = list(csv.DictReader(open(ROOT / "results/ecm/validation.csv")))
    assert len(rows) == s["validation_n_cycles"] == 15
    for key, val in s["validation_mean"].items():
        assert np.mean([float(r[key]) for r in rows]) == pytest.approx(val, abs=0.006)
    # identification never saw the test cycles
    assert {r["cycle"] for r in rows} == {"UDDS", "HWFET", "LA92", "US06"}
