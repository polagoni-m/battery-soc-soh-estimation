"""Thermal model and electro-thermal coupling: analytic checks, synthetic-truth recovery, energy
balance, and the committed results. No raw data needed."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from batt import ecm, ocv as ocvmod, thermal as thm

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def model():
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    return ecm.EcmParams.load(ROOT / "results/ecm/ecm_2rc.json"), tab


ONE = thm.OneState(120.0, 2.0)
TWO = thm.TwoState(60.0, 30.0, 1.5, 2.0)


def test_one_state_step_response_is_analytic():
    q = np.full(600, 3.0)
    t = thm.surface_temperature(ONE, q, 25.0)
    k = np.arange(600)
    assert np.allclose(t, 25 + 6.0 * (1 - np.exp(-k / 240.0)), atol=1e-10)


def test_two_state_matches_ode_and_steady_state():
    from scipy.integrate import solve_ivp
    f = lambda t, x: [(2.0 - (x[0] - x[1]) / TWO.rcs) / TWO.cc,  # noqa: E731
                      ((x[0] - x[1]) / TWO.rcs - x[1] / TWO.rsa) / TWO.cs]
    sol = solve_ivp(f, (0, 400), [0, 0], t_eval=np.arange(400), rtol=1e-10, atol=1e-12)
    assert np.allclose(thm.surface_temperature(TWO, np.full(400, 2.0), 0.0), sol.y[1], atol=1e-7)
    assert thm.surface_temperature(TWO, np.full(20000, 2.0), 0.0)[-1] == pytest.approx(2.0 * TWO.rsa, rel=1e-9)


def test_two_state_reduces_to_one_state_for_small_internal_resistance():
    q = np.random.default_rng(0).uniform(0, 5, 2000)
    lumped = thm.surface_temperature(thm.TwoState(70.0, 50.0, 1e-4, 2.0), q, 10.0)
    assert np.allclose(lumped, thm.surface_temperature(ONE, q, 10.0), atol=0.05)


def _synthetic(th, noise, seed):
    rng = np.random.default_rng(seed)
    runs = []
    for ta in (0.0, 25.0, 40.0):
        q = np.repeat(rng.uniform(0, 3, 60), 60)
        q[-600:] = 0.0
        y = thm.surface_temperature(th, q, ta) + noise * rng.standard_normal(len(q))
        runs.append((q, 0.105 * np.round(y / 0.105) if noise else y, ta))
    return runs


def test_fit_recovers_synthetic_truth():
    th, r = thm.fit(thm.OneState, _synthetic(ONE, 0.05, 1), [45.0, 5.0])
    assert th.c == pytest.approx(ONE.c, rel=0.02) and th.r == pytest.approx(ONE.r, rel=0.02) and r < 0.08


def test_two_state_split_is_not_identifiable_from_the_surface():
    """A perfect fit to noise-free data fixes three transfer-function coefficients, not four parameters."""
    runs = _synthetic(TWO, 0.0, 2)
    th, r = thm.fit(thm.TwoState, runs, [80.0, 20.0, 1.0, 3.0])
    assert r < 1e-6 and th.identifiable() == pytest.approx(TWO.identifiable(), rel=1e-4)
    alt = TWO.equivalent(20.0)
    assert alt.rcs / TWO.rcs > 1.2 and alt.identifiable() == pytest.approx(TWO.identifiable(), rel=1e-12)
    q, y, ta = runs[0]
    assert np.max(np.abs(thm.surface_temperature(alt, q, ta) - y)) < 1e-9


def test_profile_minimum_at_fit():
    runs = _synthetic(ONE, 0.05, 3)
    th, r = thm.fit(thm.OneState, runs, [45.0, 5.0])
    pr = thm.profile(thm.OneState, th, "r", [0.8 * th.r, th.r, 1.2 * th.r], runs)
    assert pr[1] == pytest.approx(r, rel=1e-6) and pr[0] > pr[1] < pr[2]


def test_step_heat_equals_fine_integration():
    r0, r, tau, i, v0, dt = 0.02, [0.01, 0.02], [3.0, 90.0], 7.0, [0.05, -0.01], 1.0
    a = [math.exp(-dt / t) for t in tau]
    s = (np.arange(200000) + 0.5) * dt / 200000
    q = i * i * r0
    for j in range(2):
        v = r[j] * i + (v0[j] - r[j] * i) * np.exp(-s / tau[j])
        q += float(np.mean(v * v / r[j]))
    assert thm.step_heat(i, r0, r, tau, a, v0, dt) == pytest.approx(q, rel=1e-9)


def test_energy_balance_electrical_and_thermal():
    """Constant parameters: OCV energy = terminal energy + heat + energy stored in the RC branches;
    heat = energy stored in the cell + energy lost to ambient."""
    r0, r, tau = 0.03, [0.015, 0.02], [5.0, 80.0]
    p = ecm.EcmParams.constant(r0, r, tau)
    flat = ocvmod.OcvTable(np.array([0.0, 50.0]), ocvmod.SOC_GRID, np.full((2, 201), 3.7), np.array([3.0, 3.0]))
    cell = thm.CoupledCell(p, flat, ONE, 3.0, 0.9, 20.0)
    i = np.repeat(np.random.default_rng(4).uniform(-5, 10, 80), 10)
    e_heat = e_ocv_minus_term = e_loss = 0.0
    for x in i:
        v0, t0 = list(cell.v), cell.temp
        cell.step(x)
        # exact mean RC voltage over the step
        vm = sum(r[j] * x + (v0[j] - r[j] * x) * tau[j] * (1 - math.exp(-1 / tau[j])) for j in range(2))
        e_ocv_minus_term += (r0 * x + vm) * x
        e_heat += cell.heat
        tss = 20.0 + ONE.r * cell.heat
        tau_t = ONE.r * ONE.c
        tm = tss + (t0 - tss) * tau_t * (1 - math.exp(-1 / tau_t))
        e_loss += (tm - 20.0) / ONE.r
    stored = sum(0.5 * (tau[j] / r[j]) * cell.v[j] ** 2 for j in range(2))
    assert e_ocv_minus_term == pytest.approx(e_heat + stored, rel=1e-10)
    assert e_heat == pytest.approx(ONE.c * (cell.temp - 20.0) + e_loss, rel=1e-10)


def test_prescribed_temperature_matches_uncoupled_simulator(model):
    p, tab = model
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q = tab.capacity(25.0)
    s0 = 1 + snip[0, 3] / q
    v, soc, _ = ecm.simulate(p, tab, snip[:, 1], 1.0, snip[:, 4], s0, q)
    r = thm.simulate_coupled(p, tab, ONE, snip[:, 1], q, s0, 25.0, temp=snip[:, 4])
    assert np.max(np.abs(r["v"] - v)) < 1e-12 and np.max(np.abs(r["soc"] - soc)) < 1e-12


def test_committed_model_on_held_out_snippet(model):
    """First 1200 s of the held-out 25 degC US06 test: better than holding the start temperature."""
    p, tab = model
    one = thm.load_params(ROOT / "results/thermal/thermal_params.json")["one_state"]
    snip = np.loadtxt(ROOT / "data/derived/lg_hg2_us06_25C_1hz_head.csv", delimiter=",", skiprows=1)
    q = tab.capacity(25.0)
    t = thm.simulate_coupled(p, tab, one, snip[:, 1], q, 1 + snip[0, 3] / q, snip[0, 4])["temp"]
    e = lambda x: np.sqrt(np.mean((x - snip[:, 4]) ** 2))  # noqa: E731
    assert e(t) < 0.5 * e(snip[0, 4])


def test_coupled_heating_lowers_cold_resistance(model):
    p, tab = model
    hot = thm.simulate_coupled(p, tab, thm.OneState(40.0, 6.0), np.full(300, 6.0), 2.6, 0.9, 0.0)
    iso = thm.simulate_coupled(p, tab, thm.OneState(40.0, 6.0), np.full(300, 6.0), 2.6, 0.9, 0.0, temp=0.0)
    assert hot["temp"][-1] > 5.0 and hot["v"][-1] > iso["v"][-1]


def test_committed_thermal_summary_is_consistent():
    s = json.loads((ROOT / "results/thermal/summary.json").read_text())
    p = thm.load_params(ROOT / "results/thermal/thermal_params.json")
    f, g = s["fit"]["one_state"], s["fit"]["two_state"]
    assert (round(p["one_state"].c, 2), round(p["one_state"].r, 3)) == (f["c_j_per_k"], f["r_k_per_w"])
    assert round(p["one_state"].c * p["one_state"].r, 1) == f["tau_s"]
    assert [round(getattr(p["two_state"], n), d) for n, d in (("cc", 2), ("cs", 2), ("rcs", 3), ("rsa", 3))] == \
        [g[k] for k in ("cc_j_per_k", "cs_j_per_k", "rcs_k_per_w", "rsa_k_per_w")]
    h = s["held_out"]
    assert h["n_cycles"] == 15 and h["cycles_better_than_constant"] == 15
    e = json.loads((ROOT / "results/ecm/summary.json").read_text())
    assert s["voltage_rmse_mv_held_out"]["measured_temperature"] == e["validation_mean"]["rmse_mv_2rc_refined"]
    soc = json.loads((ROOT / "results/soc/summary.json").read_text())["by_scenario"]["nominal"]
    ts = json.loads((ROOT / "results/thermal_soc/summary.json").read_text())["mean_rmse_pct"]
    for f in ("EKF-2RC", "EKF+bias-2RC"):
        assert ts[f]["nominal"]["sensor"] == soc[f]["rmse_pct_mean"]
