"""SOC filters on synthetic data with known truth (model = plant, so errors are attributable)."""
import json
from pathlib import Path

import numpy as np
import pytest

from batt import ecm, estimators as est, ocv as ocvmod

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def plant():
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    p = ecm.EcmParams.load(ROOT / "results/ecm/ecm_2rc.json")
    rng = np.random.default_rng(1)
    n = 5400
    # pulsed discharge profile with regen, 1 Hz
    base = 1.2 + 1.0 * np.sin(np.arange(n) / 37.0) + 3.0 * (rng.random(n) > 0.9)
    i = np.where((np.arange(n) // 120) % 5 == 4, -1.0, base)
    q = tab.capacity(25.0)
    v, soc, _ = ecm.simulate(p, tab, i, 1.0, 25.0, 0.95, q)
    return p, tab, q, i, v, soc


def run(f, i, v):
    out, dt = est.run_filter(f, i, v, 25.0, 1.0)
    return out, dt


def test_coulomb_counter_exact_on_clean_current(plant):
    p, tab, q, i, v, soc = plant
    out, _ = run(est.CoulombCounter(q, soc[0]), i, v)
    assert np.max(np.abs(out - soc)) < 1e-12


@pytest.mark.parametrize("cls", [est.EKF, est.UKF])
def test_filters_converge_from_wrong_initial_soc(plant, cls):
    p, tab, q, i, v, soc = plant
    rng = np.random.default_rng(2)
    vn = v + 0.005 * rng.standard_normal(len(v))
    f = cls(p, tab, q, soc[0] - 0.3, est.Tuning(sigma_v=0.005))
    out, _ = run(f, i, vn)
    err = out - soc
    assert abs(err[0]) < 0.3
    assert np.sqrt(np.mean(err[600:] ** 2)) < 0.01
    m = est.metrics(np.arange(len(err), dtype=float), out, soc)
    assert m["t_conv_s"] < 600


def test_bias_augmented_ekf_estimates_current_offset(plant):
    p, tab, q, i, v, soc = plant
    bias = 0.1
    f = est.EKF(p, tab, q, soc[0], est.Tuning(sigma_v=0.005), est_bias=True)
    out, _ = run(f, i + bias, v)
    assert f.x[-1] == pytest.approx(bias, abs=0.03)
    plain = est.EKF(p, tab, q, soc[0], est.Tuning(sigma_v=0.005))
    out2, _ = run(plain, i + bias, v)
    cc, _ = run(est.CoulombCounter(q, soc[0]), i + bias, v)
    e_aug = np.abs(out[-1] - soc[-1])
    assert e_aug < 0.01
    assert np.abs(cc[-1] - soc[-1]) > 0.04          # CC drifts with the bias


def test_metrics_convergence_definition():
    t = np.arange(2000, dtype=float)
    ref = np.zeros_like(t)
    est_ = np.where(t < 100, 0.1, 0.0)
    est_[1500:1510] = 0.05                           # short excursion after convergence
    m = est.metrics(t, est_, ref, band=0.02, hold=600)
    assert m["t_conv_s"] == 100
    assert m["max_abs"] == pytest.approx(0.1)


def test_fast_tables_match_vectorised_lookups(plant):
    p, tab, *_ = plant
    ft = est.FastTables(p, tab)
    for s in (0.0, 0.031, 0.5, 0.97, 1.0):
        for T in (-5.0, 3.3, 25.0, 33.0, 50.0):
            r0, r, tau = p.lookup(s, T)
            a, b, c = ft.params(s, T)
            assert a == pytest.approx(float(r0), rel=1e-12)
            assert np.allclose(b, r, rtol=1e-12) and np.allclose(c, tau, rtol=1e-12)
            if 0 < s < 1:
                assert ft.ocv_and_slope(s, T)[0] == pytest.approx(float(tab(s, T)), abs=1e-12)


def test_committed_soc_summary_matches_metrics_csv():
    import csv
    s = json.loads((ROOT / "results/soc/summary.json").read_text())
    rows = list(csv.DictReader(open(ROOT / "results/soc/metrics.csv")))
    for sc, d in s["by_scenario"].items():
        for f, m in d.items():
            rr = [float(r["rmse"]) for r in rows if r["scenario"] == sc and r["filter"] == f]
            assert len(rr) == s["n_cycles"] == 15
            assert 100 * np.mean(rr) == pytest.approx(m["rmse_pct_mean"], abs=0.006)
