import csv
import json
from pathlib import Path

import numpy as np
import pytest

from batt import soh

ROOT = Path(__file__).resolve().parents[1]


def synthetic_charge(cap_mah, peak_v=3.78, n=4000):
    """Charge curve whose dQ/dV is a Gaussian peak on a flat background."""
    v = np.linspace(3.3, 4.2, n)
    dens = 200 + 3000 * np.exp(-0.5 * ((v - peak_v) / 0.03) ** 2)
    q = np.concatenate([[0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(v))])
    return v, q * cap_mah / q[-1]


def test_ica_finds_peak_and_partial_charge_scales_with_capacity():
    v, q = synthetic_charge(700.0)
    f = soh.features(v, q)
    assert f[2] == pytest.approx(3.78, abs=0.01)
    v2, q2 = synthetic_charge(560.0)
    f2 = soh.features(v2, q2)
    assert f2[0] / f[0] == pytest.approx(0.8, rel=1e-3)


def test_ridge_recovers_linear_relation():
    rng = np.random.default_rng(0)
    X = rng.standard_normal((200, 3))
    y = 2.0 * X[:, 0] - 1.0 * X[:, 2] + 5.0
    m = soh.Ridge(1e-8).fit(X, y)
    assert np.allclose(m.predict(X), y, atol=1e-5)


def test_scalar_rls_tracks_capacity_fade():
    rls = soh.ScalarRLS(theta0=740.0, p0=1e4, lam=0.9)
    rng = np.random.default_rng(3)
    for cap in np.linspace(740, 600, 60):
        for ds in (0.4, 0.5, 0.6):
            rls.update(ds, cap * ds + rng.normal(0, 0.5))
    assert rls.theta == pytest.approx(600, abs=10)   # forgetting factor 0.9: small lag behind the fade


def test_eol_crossing_and_power_law():
    n = np.arange(0, 6001, 100, dtype=float)
    a, b = 0.06, 0.8
    s = 1 - a * (n / 1000) ** b
    eol = soh.eol_crossing(n, s, 0.8)
    assert eol == pytest.approx(soh.power_law_eol(a, b), rel=2e-3)
    a2, b2 = soh.fit_power_law(n, s)
    assert a2 == pytest.approx(a, rel=1e-6) and b2 == pytest.approx(b, rel=1e-6)
    # MAP with a tight prior at the truth returns the truth
    a3, b3 = soh.map_power_law(n[:20], s[:20], np.array([np.log(a), b]), np.eye(2) * 1e-6)
    assert a3 == pytest.approx(a, rel=1e-3) and b3 == pytest.approx(b, rel=1e-3)
    assert np.isnan(soh.eol_crossing(n, np.ones_like(n)))


def test_linear_eol():
    n = np.arange(0, 2001, 100.0)
    s = 1 - 1e-4 * n
    assert soh.linear_eol(n, s, 0.8) == pytest.approx(2000.0)


def test_committed_soh_results_are_leave_one_cell_out_and_consistent():
    s = json.loads((ROOT / "results/soh/summary.json").read_text())
    rows = list(csv.DictReader(open(ROOT / "results/soh/soh_predictions.csv")))
    assert s["n_cells"] == 8 and s["n_checkpoints"] == len(rows)
    e = np.array([float(r["ridge4_mah"]) - float(r["cap_mah"]) for r in rows])
    assert np.mean(np.abs(e)) == pytest.approx(s["soh_estimation"]["ridge_4_features"]["mae_mah"], abs=0.01)
    rul = list(csv.DictReader(open(ROOT / "results/soh/rul.csv")))
    for cp, d in s["rul"].items():
        rr = [r for r in rul if r["checkpoint"] == cp]
        err = [abs(float(r["linear_eol"]) - float(r["actual_eol"])) for r in rr]
        assert np.mean(err) == pytest.approx(d["linear_eol"]["mae_cycles"], abs=1.0)
        assert all(int(r["checkpoint"]) < float(r["actual_eol"]) for r in rr)
