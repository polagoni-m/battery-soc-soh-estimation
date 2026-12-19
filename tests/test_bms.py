import json
from pathlib import Path

import pytest

from batt import bms

ROOT = Path(__file__).resolve().parents[1]
N = 4


def inp(v=3.7, t=25.0, i=0.0, v_bus=0.0, enable=False, reset=False, **cells):
    vc = [v] * N
    tc = [t] * N
    for k, val in cells.items():
        idx = int(k[1:])
        (vc if k[0] == "v" else tc)[idx] = val
    return bms.BmsInputs(vc, tc, i, v_bus, enable, reset)


def started(cfg=None):
    b = bms.Bms(cfg or bms.BmsConfig(), N)
    b.step(inp(enable=True))
    assert b.state == bms.PRECHARGE
    y = b.step(inp(enable=True, v_bus=4 * 3.7))
    assert y.state == bms.RUN and y.contactor_pos and y.contactor_neg and not y.precharge_relay
    return b


def test_precharge_sequence_and_timeout():
    b = bms.Bms(bms.BmsConfig(), N)
    y = b.step(inp(enable=True))
    assert y.precharge_relay and y.contactor_neg and not y.contactor_pos
    steps = 1
    while y.state == bms.PRECHARGE:
        y = b.step(inp(enable=True, v_bus=1.0))
        steps += 1
    assert y.state == bms.FAULT and y.faults == bms.F_PRECHARGE
    assert steps * 0.1 == pytest.approx(3.1, abs=0.11)
    assert not (y.contactor_neg or y.contactor_pos or y.precharge_relay)


@pytest.mark.parametrize("field,value,bit,n", [
    ("v1", 4.30, bms.F_OV, 5), ("v2", 2.40, bms.F_UV, 5), ("t3", 65.0, bms.F_OT, 10)])
def test_cell_faults_debounce_and_latch(field, value, bit, n):
    b = started()
    for _ in range(n - 1):
        y = b.step(inp(enable=True, v_bus=14.8, **{field: value}))
        assert y.faults == 0 and y.state == bms.RUN
    y = b.step(inp(enable=True, v_bus=14.8, **{field: value}))
    assert y.faults & bit and y.state == bms.FAULT and not y.contactor_pos
    # latched after the condition clears
    y = b.step(inp(enable=True, v_bus=14.8))
    assert y.state == bms.FAULT


def test_debounce_counter_resets_on_glitch():
    b = started()
    for k in range(20):
        v = 4.30 if k % 4 != 3 else 4.0       # 3 bad samples, 1 good, repeating
        y = b.step(inp(enable=True, v_bus=14.8, v0=v))
    assert y.faults == 0


def test_overcurrent_short_spike_ignored_long_spike_trips():
    b = started()
    for _ in range(2):
        y = b.step(inp(enable=True, v_bus=14.8, i=30.0))
    y = b.step(inp(enable=True, v_bus=14.8, i=5.0))
    assert y.faults == 0
    for _ in range(3):
        y = b.step(inp(enable=True, v_bus=14.8, i=-9.0))
    assert y.faults == bms.F_OC_CHG


def test_fault_reset_requires_disable_and_cleared_condition():
    b = started()
    for _ in range(3):
        b.step(inp(enable=True, v_bus=14.8, i=30.0))
    assert b.state == bms.FAULT
    y = b.step(inp(enable=True, reset=True))           # still enabled: no reset
    assert y.state == bms.FAULT
    y = b.step(inp(enable=False, reset=True))
    assert y.state == bms.STANDBY and y.faults == 0
    b2 = started()
    for _ in range(5):
        b2.step(inp(enable=True, v_bus=14.8, v0=4.3))
    y = b2.step(inp(enable=False, reset=True, v0=4.3))  # condition still present
    assert y.state == bms.FAULT and y.faults & bms.F_OV


def test_charging_below_freezing_is_a_fault():
    b = started()
    for _ in range(10):
        y = b.step(inp(enable=True, v_bus=14.8, t=-10.0, i=-2.0))
    assert y.faults & bms.F_UT_CHG


def test_derating_curves():
    b = started()
    c = b.cfg
    y = b.step(inp(enable=True, v_bus=14.8, t=52.5))
    assert y.i_lim_dis == pytest.approx(c.i_max_dis * 0.5)
    y = b.step(inp(enable=True, v_bus=14.8, v=3.0))
    assert y.i_lim_dis == pytest.approx(c.i_max_dis * 0.5)
    y = b.step(inp(enable=True, v_bus=14.8, v=4.15))
    assert y.i_lim_chg == pytest.approx(c.i_max_chg * 0.5)
    y = b.step(inp(enable=True, v_bus=14.8, t=5.0))
    assert y.i_lim_chg == pytest.approx(c.i_max_chg * 0.5)
    y = b.step(inp(enable=False))
    assert y.i_lim_dis == 0.0 and y.i_lim_chg == 0.0


def test_balancing_hysteresis_and_inhibit():
    b = bms.Bms(bms.BmsConfig(), N)
    y = b.step(inp(v=3.9, v1=3.915))
    assert y.balance == [False, True, False, False]
    y = b.step(inp(v=3.9, v1=3.905))                     # inside hysteresis band: stays on
    assert y.balance[1]
    y = b.step(inp(v=3.9, v1=3.902))
    assert not y.balance[1]
    y = b.step(inp(v=3.9, v1=3.915, i=5.0))              # discharging: inhibited
    assert not any(y.balance)
    y = b.step(inp(v=3.3, v1=3.35))                      # below the top-balancing voltage
    assert not any(y.balance)


def test_committed_bms_scenarios():
    s = json.loads((ROOT / "results/bms/summary.json").read_text())
    assert s["precharge_fail"]["faults"] == ["PRECHARGE_TIMEOUT"]
    assert s["overcurrent"]["short_spike_0p2s_tripped"] is False
    assert s["overcurrent"]["state_after_reset"] == "STANDBY"
    assert s["overcharge"]["final_state"] == "FAULT"
    on, off = s["balancing"]["balancing_on"], s["balancing"]["balancing_off"]
    assert on["soc_spread_after_each_charge_and_rest_pct"][-1] < off["soc_spread_after_each_charge_and_rest_pct"][-1]
    assert on["discharge_ah_per_cycle"][-1] > off["discharge_ah_per_cycle"][-1]
