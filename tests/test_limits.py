"""Predictive limits: constraint checks on a finer plant, monotonic trends, committed results."""
import csv
import json
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from batt import ecm, limits as lim, ocv as ocvmod, thermal as thm
from batt.estimators import FastTables

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


@pytest.fixture(scope="module")
def m():
    d = json.loads((ROOT / "results/ecm/ocv_table.json").read_text())
    tab = ocvmod.OcvTable(np.array(d["temps"]), np.array(d["soc"]), np.array(d["ocv"]), np.array(d["q_ah"]))
    p = ecm.EcmParams.load(ROOT / "results/ecm/ecm_2rc.json")
    return p, tab, FastTables(p, tab), thm.load_params(ROOT / "results/thermal/thermal_params.json")["one_state"]


def test_constant_parameter_limit_is_analytic():
    """Flat OCV, constant R: I = (OCV - Vmin) / (R0 + sum R_j (1 - exp(-H/tau_j)))."""
    p = ecm.EcmParams.constant(0.03, [0.02, 0.03], [4.0, 60.0])
    tab = ocvmod.OcvTable(np.array([0.0, 50.0]), ocvmod.SOC_GRID, np.full((2, 201), 3.6), np.array([3.0, 3.0]))
    L = lim.Limiter(FastTables(p, tab), thm.OneState(1e6, 1.0), lim.LimitConfig(i_max_dis=100.0), 1e4)
    for h in (2, 10, 30):
        r = 0.03 + 0.02 * (1 - math.exp(-h / 4)) + 0.03 * (1 - math.exp(-h / 60))
        i, pw, why = L.limit(lim.CellState(0.5), h)
        assert i == pytest.approx(0.8 / r, rel=1e-5) and pw == pytest.approx(2.8 * i, rel=1e-5) and why == lim.VOLTAGE
        assert L.closed_form(lim.CellState(0.5), h) == pytest.approx(0.8 / r, rel=1e-9)


@pytest.mark.parametrize("temp,soc,soh,chg", [(0, 0.3, 1.0, False), (25, 0.1, 0.8, False), (40, 0.12, 0.9, False),
                                              (10, 0.9, 1.0, True), (25, 0.95, 0.8, True)])
def test_limit_is_tight_on_finer_plant(m, temp, soc, soh, chg):
    p, tab, ft, th = m
    q, rs = tab.capacity(temp) * soh, lim.resistance_scale(soh, 3.6)
    cfg = lim.LimitConfig()
    x = lim.CellState(soc, temp=float(temp), t_amb=float(temp))
    for h in (2, 10, 30):
        i, _, why = lim.Limiter(ft, th, cfg, q, rs).limit(x, h, chg)
        assert why == lim.VOLTAGE

        def worst(cur):
            c = thm.CoupledCell(p, tab, th, q, soc, temp, dt=0.1, r_scale=rs, tab=ft)
            sg = -1.0 if chg else 1.0
            e = -1.0
            for _ in range(10 * h + 1):
                v = c.terminal(sg * cur)
                e = max(e, v - cfg.v_max if chg else cfg.v_min - v)
                c.step(sg * cur)
            return e
        assert worst(i) < 2e-3 and worst(1.02 * i) > 0.0


def test_temperature_constraint_binds_on_a_long_horizon(m):
    _, tab, ft, th = m
    L = lim.Limiter(ft, th, lim.LimitConfig(), tab.capacity(40), 2.0)
    x = lim.CellState(0.9, temp=45.0, t_amb=45.0)
    i, _, why = L.limit(x, 300)
    assert why == lim.TEMPERATURE and L.predict(x, i, 300, False)[0] == lim.NONE
    assert L.predict(x, 1.01 * i, 300, False)[0] == lim.TEMPERATURE


def test_temperature_limit_keeps_the_margin(m):
    """The hold must end 0.9 degC below the 55 degC limit, stepped here without the limiter."""
    p, tab, ft, th = m
    from run_limits import limit_config
    for cfg in (lim.LimitConfig(), limit_config()):
        for temp in (40.0, 45.0, 50.0):
            q = tab.capacity(temp)
            i, _, why = lim.Limiter(ft, th, cfg, q).limit(lim.CellState(0.9, temp=temp, t_amb=temp), 300)
            c = thm.CoupledCell(p, tab, th, q, 0.9, temp, tab=ft)
            for _ in range(300):
                c.step(i)
            assert why == lim.TEMPERATURE and c.temp == pytest.approx(54.1, abs=1e-3)


@pytest.mark.parametrize("soh", [0.7, 0.75, 0.8])
def test_charge_limit_near_empty_and_discharge_limit_near_full(m, soh):
    """A charge request is not judged by the discharge limits (5 % SOC, 2.8 V), nor the reverse."""
    from run_limits import limit_config
    _, tab, ft, th = m
    L = lim.Limiter(ft, th, limit_config(), tab.capacity(25) * soh, lim.resistance_scale(soh, 3.62))
    slope = np.max(-np.diff(L.cfg.chg_c_rate)) * (len(L.cfg.chg_c_rate) - 1)
    for h in (2, 10, 30):
        chg = [L.limit(lim.CellState(s), h, True) for s in (0.0, 0.01, 0.03, 0.049, 0.051)]
        assert all(a[0] > 4.0 and a[2] in (lim.PLATING, lim.RATING) for a in chg)
        assert all(a[0] >= b[0] for a, b in zip(chg, chg[1:])) 
        # 4.9 to 5.1 % SOC straddles the discharge floor: no step beyond the slope of the charge-rate curve
        assert chg[3][0] - chg[4][0] <= 0.002 * L.q_ah * slope + 1e-3
        assert all(L.limit(lim.CellState(s), h)[0] == 0.0 for s in (0.0, 0.03, 0.049))
        for s in (0.95, 0.99, 1.0):
            # polarised by a charge: rest voltage above 4.2 V must not block a discharge
            i, _, why = L.limit(lim.CellState(s, -0.05, -0.05), h)
            assert i > 5.0 and why in (lim.VOLTAGE, lim.RATING)
        assert L.limit(lim.CellState(1.0), h, True)[0] == 0.0


def test_limit_matches_brute_force_scan(m):
    """Independent of Limiter.predict: envelope and scan are written out in scripts/run_limits.py."""
    from run_limits import limit_config, scan_limit
    p, tab, ft, th = m
    cfg = limit_config()
    rng = np.random.default_rng(11)
    for k in range(60):
        soh, temp = rng.uniform(0.7, 1.0), rng.uniform(2.0, 54.0)
        soc = rng.uniform(0.0, 0.06) if k % 2 else rng.uniform(0.0, 1.0)
        q, rs = tab.capacity(temp) * soh, lim.resistance_scale(soh, 3.62)
        x = lim.CellState(soc, *rng.uniform(-0.03, 0.04, 2), temp, min(temp, 40.0))
        for chg in (False, True):
            h = int(rng.choice([2, 10, 30]))
            i = lim.Limiter(ft, th, cfg, q, rs).limit(x, h, chg)[0]
            lo, hi = scan_limit(p, tab, ft, th, cfg, x, h, chg, q, rs)
            assert lo - 1e-5 <= i <= hi + 1e-5, (x, h, chg, i, lo, hi)


def test_trends_and_edges(m):
    _, tab, ft, th = m
    cfg = lim.LimitConfig()
    L = lim.Limiter(ft, th, cfg, 2.78)
    x = lim.CellState(0.12, temp=10.0, t_amb=10.0)
    assert L.limit(x, 2)[0] > L.limit(x, 10)[0] > L.limit(x, 30)[0] > 0
    assert L.limit(replace(x, temp=25.0), 10)[0] > L.limit(x, 10)[0]
    assert lim.Limiter(ft, th, cfg, 2.2, 1.7).limit(x, 10)[0] < L.limit(x, 10)[0]
    assert L.limit(replace(x, soc=0.04), 10)[0] == 0.0                       # below the SOC floor
    assert L.limit(replace(x, temp=0.0), 10, True)[0] == 0.0                 # no charging at 0 degC
    assert L.limit(replace(x, soc=0.6, temp=56.0), 10)[0] == 0.0             # above the temperature limit
    i, _, why = L.limit(replace(x, soc=0.6, temp=52.5, t_amb=25.0), 10)
    assert i == pytest.approx(0.5 * cfg.i_max_dis) and why == lim.RATING


def test_charge_rate_curve_enters_the_charge_limit(m):
    _, tab, ft, th = m
    curve = tuple(np.linspace(2.0, 0.2, 11))
    assert lim.charge_rate_cap(curve, 0.55) == pytest.approx(2.0 - 0.55 * 1.8)
    L = lim.Limiter(ft, th, replace(lim.LimitConfig(), chg_c_rate=curve), 2.78)
    x = lim.CellState(0.6, temp=25.0)
    i, _, why = L.limit(x, 10, True)
    assert why == lim.PLATING and i < 6.0
    soc_end = 0.6 + 10 * i / 3600 / 2.78
    assert i == pytest.approx(2.78 * lim.charge_rate_cap(curve, soc_end), rel=1e-4)


def test_committed_grid():
    rows = list(csv.DictReader(open(ROOT / "results/limits/grid.csv", encoding="utf-8")))
    s = json.loads((ROOT / "results/limits/summary.json").read_text())
    g = s["grid"]
    nz = [r for r in rows if float(r["limit_a"]) > 0]
    assert len(rows) == g["n_limits"] and len(nz) == g["n_nonzero"]
    assert max(float(r["excess_v_mv"]) for r in nz) == g["max_voltage_excess_mv_at_limit"] < 2.0
    assert max(float(r["excess_t_mk"]) for r in nz) < 0 and max(float(r["excess_soc_pct"]) for r in nz) < 1e-3
    assert g["of_those_violated_2pct_above"] == g["limits_set_by_prediction"]
    b = s["brute_force_scan"]
    assert b["agree"] == b["n_limits"] == 1296
    low = [r for r in rows if float(r["soc"]) < 0.05 and r["direction"] == "charge" and int(r["temp_c"]) not in (0,)]
    assert low and all(float(r["limit_a"]) > 0 for r in low)
    assert s["closed_loop"]["with_limiter"]["bms_fault"] is None and s["closed_loop"]["without_limiter"]["bms_fault"]
