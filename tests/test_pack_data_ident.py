"""Synthetic-truth tests for the 1 Hz resampler, HPPC window splitting, stage-2 refinement
and the series-pack simulator (none of these need the raw data)."""
import numpy as np
import pytest

from batt import ecm, ocv as ocvmod
from batt.data import Series, resample_1hz
from batt.pack import Pack, PackConfig


def synthetic_ocv(soc):
    return 3.0 + 1.1 * soc - 0.25 * np.exp(-20 * soc) + 0.1 * soc ** 3


def make_table(f=synthetic_ocv, temps=(0.0, 25.0), q=(2.6, 2.8)):
    s = ocvmod.SOC_GRID.copy()
    return ocvmod.OcvTable(np.array(temps), s, np.array([f(s) for _ in temps]), np.array(q))


# ------------------------------------------------------------------ 1 Hz resampling
def test_resample_1hz_preserves_charge_and_bin_means():
    rng = np.random.default_rng(0)
    t = np.round(np.arange(0.0, 600.0, 0.1), 6)
    i = 3.0 * np.sin(t / 7.0) + rng.normal(0, 0.2, t.size)
    v = 3.7 - 0.02 * i
    ah = -np.concatenate([[0.0], np.cumsum(i[:-1] * np.diff(t))]) / 3600.0
    s = Series("synthetic", 25.0, t, i, v, ah, np.full(t.size, 25.0))
    r = resample_1hz(s)
    assert np.allclose(np.diff(r.t), 1.0)
    # charge throughput: the bin currents integrate to the same Ah as the 10 Hz record
    assert np.sum(r.i) / 3600.0 == pytest.approx(np.sum(i[:-1] * 0.1) / 3600.0, abs=1e-9)
    # voltage is the plain mean of the ten samples in each bin
    k = 123
    assert r.v[k] == pytest.approx(np.mean(v[(t >= k) & (t < k + 1)]), abs=1e-12)
    assert np.allclose(r.temp, 25.0)


def test_resample_1hz_fills_empty_bins_by_interpolation():
    t = np.array([0.0, 0.5, 1.0, 1.5, 4.0, 4.5, 5.0])   # no samples in [2, 4)
    v = np.array([3.0, 3.0, 3.2, 3.2, 3.8, 3.8, 3.8])
    s = Series("gap", 25.0, t, np.zeros(t.size), v, np.zeros(t.size), np.full(t.size, 25.0))
    r = resample_1hz(s)
    assert len(r) == 5
    assert r.v[1] == pytest.approx(3.2) and r.v[4] == pytest.approx(3.8)
    assert r.v[2] == pytest.approx(3.2 + (3.8 - 3.2) / 3) and r.v[3] == pytest.approx(3.2 + 2 * (3.8 - 3.2) / 3)


# ---------------------------------------------------------------- HPPC window split
def synthetic_hppc(levels=3, dt=1.0):
    """Rest 1500 s, then per level: 3 A / 10 s discharge pulse, 40 s rest, -2.25 A / 10 s
    charge pulse, 600 s rest, 0.9 A SOC-step discharge for 1000 s, 1500 s rest."""
    i = [np.zeros(int(1500 / dt))]
    for _ in range(levels):
        for amp, dur in ((3.0, 10), (0.0, 40), (-2.25, 10), (0.0, 600), (0.9, 1000), (0.0, 1500)):
            i.append(np.full(int(dur / dt), amp))
    i = np.concatenate(i)
    t = np.arange(i.size) * dt
    ah = -np.concatenate([[0.0], np.cumsum(i[:-1])]) * dt / 3600.0
    v = 3.7 - 0.02 * i
    return t, i, v, ah


def test_find_hppc_windows_one_window_per_soc_level():
    t, i, v, ah = synthetic_hppc(levels=3)
    q = 2.8
    wins = ecm.find_hppc_windows(t, i, v, ah, q, 25.0, pre=30.0)
    assert len(wins) == 3
    for k, w in enumerate(wins):
        assert w.temp == 25.0 and w.t[0] == 0.0
        # the window opens 'pre' seconds before its 3 A pulse and stops before the 0.9 A step
        j0 = np.flatnonzero(w.i > 2.5)[0]
        assert w.t[j0] == pytest.approx(30.0)
        assert not np.any((w.i > 0.6) & (w.i < 1.2))
        # SOC at the start of level k: full minus k SOC steps (0.25 Ah each) and the pulses
        step_ah = 0.9 * 1000 / 3600 + (3.0 * 10 - 2.25 * 10) / 3600
        assert w.soc[0] == pytest.approx(1.0 - k * step_ah / q, abs=1e-9)


def test_find_hppc_windows_skips_pulse_after_short_rest():
    t, i, v, ah = synthetic_hppc(levels=1)
    # a second 3 A pulse 100 s after the charge pulse is inside the level, not a new level
    j = int(1500 + 10 + 40 + 10 + 100)
    i = i.copy()
    i[j:j + 10] = 3.0
    wins = ecm.find_hppc_windows(t, i, v, ah, 2.8, 25.0)
    assert len(wins) == 1


def test_rest_offsets_measure_voltage_minus_table():
    tab = make_table()
    t, i, _, ah = synthetic_hppc(levels=2)
    q = 2.8
    soc = 1.0 + ah / q
    v = np.array([tab(s, 25.0) for s in soc]) + 0.004 - 0.02 * i     # +4 mV rest offset
    wins = ecm.find_hppc_windows(t, i, v, ah, q, 25.0)
    sp, off = ecm.rest_offsets(wins, tab)
    assert len(sp) == 2
    assert np.allclose(off, 0.004, atol=1e-9)
    assert sp[0] == pytest.approx(1.0, abs=1e-9)


# --------------------------------------------------------------- stage-2 refinement
def test_refine_on_cycles_recovers_resistance_scale():
    tab = make_table()
    base = ecm.EcmParams.constant(0.020, [0.010], [30.0], temps=(25.0, 40.0),
                                  soc=tuple(ecm.PARAM_SOC_GRID))
    true = ecm.EcmParams(base.n_rc, base.temps, base.soc, base.r0 * 1.3, base.r * 1.5, base.tau * 2.0)
    rng = np.random.default_rng(1)
    i = np.repeat(rng.uniform(-3.0, 6.0, 120), 20)          # 2400 s of 20 s steps, 1 Hz
    soc0, q = 0.9, 2.8
    v, soc, _ = ecm.simulate(true, tab, i, 1.0, 25.0, soc0, q)
    refined, info = ecm.refine_on_cycles(base, tab, {25.0: [(i, v, None, soc0, q)]}, reg=1e-4)
    rep = info[25.0]
    assert rep["train_rmse_mv_before"] > 10 * rep["train_rmse_mv_after"]
    assert rep["train_rmse_mv_after"] < 1.0
    mid = (base.soc > soc.min() + 0.05) & (base.soc < soc.max() - 0.05)   # SOC range the cycle covers
    assert mid.sum() >= 3
    assert np.allclose(refined.r0[0, mid], 0.026, rtol=0.03)
    assert np.allclose(refined.r[0, 0, mid], 0.015, rtol=0.1)
    # temperatures without training cycles are left as they were
    assert np.array_equal(refined.r0[1], base.r0[1]) and np.array_equal(refined.tau[:, 1], base.tau[:, 1])
    assert "refined_on" in refined.meta


def test_apply_scales_zero_is_identity_and_tau_is_global():
    base = ecm.EcmParams.constant(0.02, [0.01, 0.02], [5.0, 100.0], soc=tuple(ecm.PARAM_SOC_GRID))
    nk = len(ecm.REFINE_KNOTS)
    x = np.zeros(nk * 3 + 2)
    q = ecm._apply_scales(base, x)
    assert np.array_equal(q.r0, base.r0) and np.array_equal(q.tau, base.tau)
    x[nk * 3 + 1] = np.log(2.0)
    q = ecm._apply_scales(base, x)
    assert np.allclose(q.tau[1], 200.0) and np.allclose(q.tau[0], 5.0)
    assert base.tau[1, 0, 0] == 100.0   # the base tables are not modified in place


# ----------------------------------------------------------------- pack simulator
def make_pack(n=3, soc0=0.5, **cfg):
    p = ecm.EcmParams.constant(0.02, [0.01, 0.01], [10.0, 100.0])
    flat = make_table(lambda s: np.full_like(s, 3.7))
    return Pack(p, flat, PackConfig(n=n, **cfg), q_ah=np.full(n, 3.0), r_scale=np.ones(n),
                soc0=np.full(n, soc0))


def test_pack_precharge_follows_rc_charging_curve():
    pk = make_pack()
    dt, tau = 0.01, 50.0 * 10e-3
    for _ in range(100):                     # 1 s = 2 time constants
        pk.step(0.0, np.zeros(3, bool), pre_relay=True, main_closed=False, dt=dt)
    v_pack = 3 * 3.7
    # forward Euler on dV = (Vp - V) dt / tau
    assert pk.v_bus == pytest.approx(v_pack * (1 - (1 - dt / tau) ** 100), rel=1e-9)
    assert pk.v_bus == pytest.approx(v_pack * (1 - np.exp(-2.0)), rel=0.02)
    pk.step(0.0, np.zeros(3, bool), pre_relay=False, main_closed=True, dt=dt)
    assert pk.v_bus == pytest.approx(v_pack)


def test_pack_series_current_and_balancing_bleed():
    pk = make_pack()
    bal = np.array([False, True, False])
    for _ in range(3600):
        pk.step(0.0, bal, pre_relay=False, main_closed=False, dt=1.0)
    # only the bled cell loses charge, at about 3.7 V / 33 ohm for an hour
    assert pk.soc[0] == pk.soc[2] == 0.5
    assert 0.5 - pk.soc[1] == pytest.approx((3.7 / 33.0) / 3.0, rel=0.01)
    pk2 = make_pack()
    for _ in range(600):
        pk2.step(3.0, np.zeros(3, bool), pre_relay=False, main_closed=True, dt=1.0)
    assert np.allclose(pk2.soc, 0.5 - 600 * 3.0 / 3600 / 3.0)


def test_pack_thermal_steady_state():
    pk = make_pack(n=1, r_th=15.0, c_th=45.0)
    for _ in range(20000):                   # >> r_th * c_th = 675 s
        pk.step(4.0, np.zeros(1, bool), pre_relay=False, main_closed=True, dt=1.0)
    heat = 4.0 ** 2 * (0.02 + 0.01 + 0.01)
    assert pk.temp[0] - 25.0 == pytest.approx(heat * 15.0, rel=1e-3)
    # terminal voltage once both RC branches have settled: OCV - I (R0 + R1 + R2)
    assert pk.v_cell[0] == pytest.approx(3.7 - 4.0 * 0.04, abs=1e-9)
