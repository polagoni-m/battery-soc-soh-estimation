"""Every headline number in README.md must match the committed results files."""
import csv
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text(encoding="utf-8")


def load(rel):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def fmt(x):
    return f"{x:g}" if isinstance(x, float) else str(x)


ECM = load("results/ecm/summary.json")
SOC = load("results/soc/summary.json")
SOH = load("results/soh/summary.json")
BMS = load("results/bms/summary.json")
CB2B = load("results/c_b2b/summary.json")
PB = load("results/pybamm/summary.json")
ML = load("results/matlab/summary.json")


def timing(pattern, value):
    """A run time depends on the machine and its load, so the README is held to its order of magnitude."""
    m = re.search(pattern, README)
    assert m, pattern
    assert 0.1 < value / float(m.group(1)) < 10, (pattern, value)


def ecm_claims():
    v = ECM["validation_mean"]
    out = [v[k] for k in v]
    out += [ECM["validation_mean_by_temp"][t]["2rc_refined"] for t in ("0", "10", "25", "40")]
    out += [ECM["hppc_window_fit_rmse_mv_median_1rc"], ECM["hppc_window_fit_rmse_mv_median_2rc"]]
    out += [ECM["ocv"]["25"]["combined_model_rmse_mv"], ECM["ocv"]["25"]["c20_half_gap_mv_mean_soc10_90"],
            ECM["ocv"]["25"]["q_c20_ah"], ECM["ocv"]["0"]["q_c20_ah"]]
    return [f"{x} mV" if i < len(out) - 2 else f"{x} Ah" for i, x in enumerate(out)]


@pytest.mark.parametrize("text", ecm_claims())
def test_ecm_numbers(text):
    assert text in README


def test_ecm_cycle_count_and_worst_cycle():
    assert f"{ECM['validation_n_cycles']} held-out drive cycles" in README
    rows = list(csv.DictReader(open(ROOT / "results/ecm/validation.csv", encoding="utf-8")))
    key = next(k for k in rows[0] if "2rc" in k and "refined" in k and "gt10" not in k)
    worst = max(rows, key=lambda r: float(r[key]))
    assert "US06" in str(worst.values()) and f"{float(worst[key]):g} mV" in README


def test_soc_table():
    for scen, label in [("nominal", "| nominal |"), ("init_err", "| 30 % initial error"),
                        ("sensor", "| +100 mA bias"), ("capacity", "| capacity 10 %"),
                        ("combined", "| all of the above |")]:
        line = next(l for l in README.splitlines() if l.startswith(label))
        cells = [c.strip() for c in line.strip("|").split("|")[1:]]
        want = [str(SOC["by_scenario"][scen][f]["rmse_pct_mean"])
                for f in ("CC", "EKF-1RC", "EKF-2RC", "UKF-2RC", "EKF+bias-2RC")]
        assert cells == want, (scen, cells, want)


def test_soc_ukf_vs_ekf_claim():
    d = [SOC["by_scenario"][s]["EKF-2RC"]["rmse_pct_mean"] - SOC["by_scenario"][s]["UKF-2RC"]["rmse_pct_mean"]
         for s in SOC["by_scenario"]]
    assert round(max(d), 2) == 0.33 and "at most 0.33 % better" in README


def test_soh_numbers():
    e = SOH["soh_estimation"]
    r = e["ridge_4_features"]
    for t in (f"{r['mae_mah']} mAh", f"{r['mae_soh_pct']} %", f"{r['max_abs_mah_excl_anomalous']} mAh",
              f"{e['rls_partial_windows_fresh_ocv_map']['mae_mah']} mAh",
              f"{SOH['n_checkpoints']} checkpoints from {SOH['n_cells']} cells"):
        assert t in README, t
    eol = SOH["actual_eol_cycles"].values()
    assert f"{int(min(eol))}-{int(max(eol))} cycles" in README
    for cp in ("1000", "2000", "3000", "4000"):
        rr = SOH["rul"][cp]
        line = next(l for l in README.splitlines() if l.startswith(f"| {cp} cycles"))
        for m in ("linear_eol", "powerlaw_map_eol", "prior_only_eol"):
            assert f"{int(rr[m]['mae_cycles'])} cycles" in line


def test_bms_numbers():
    for t in (f"{BMS['startup_drive']['precharge_s']} s", f"{BMS['overcharge']['detect_latency_s']} s",
              f"{BMS['overtemp']['derating_starts_s']} s", f"{BMS['overtemp']['detect_latency_s']} s",
              f"{BMS['balancing']['cells']['soc_spread_initial_pct']} %",
              f"{BMS['balancing']['balancing_on']['soc_spread_after_each_charge_and_rest_pct'][-1]} %",
              f"{BMS['balancing']['balancing_off']['soc_spread_after_each_charge_and_rest_pct'][-1]} %",
              f"{BMS['balancing']['balancing_on']['discharge_ah_per_cycle'][-1]} Ah",
              f"{BMS['balancing']['balancing_off']['discharge_ah_per_cycle'][-1]} Ah"):
        assert t in README, t
    assert BMS["overcurrent"]["short_spike_0p2s_tripped"] is False


def test_c_b2b_numbers():
    e = CB2B["ekf"]
    assert f"{len(e['cases'])} runs, {e['total_steps']} steps" in README
    assert f"{e['max_abs_diff_soc']:.1e}" in README and e["max_abs_diff_soc"] < 1e-12
    timing(r"([\d.]+) ns", e["c_ns_per_step_median"])
    b = CB2B["bms"]
    assert all(v == 0 for v in b["mismatches"].values()) and b["max_abs_diff_current_limit_a"] == 0.0
    assert f"{b['rows']} samples" in README


def test_matlab_numbers():
    names = {p["name"] for p in ML["products_used"]}
    assert names == {"MATLAB", "Simulink"}
    assert max(c["max_abs_diff_soc"] for c in ML["cases"]) <= 1.12e-16
    assert max(c["max_abs_diff_ecm_v"] for c in ML["cases"]) <= 1.8e-14 * 1.02


def test_pybamm_ratio_claim():
    p = PB["profiles"]
    ratios = []
    for prof in p.values():
        ecm = prof["ECM2RC_rmse_mv"]
        ratios.append(min(prof[f"{m}_rmse_mv"] for m in ("SPM", "SPMe", "SPMe_cal")) / ecm)
    assert round(min(ratios), 1) >= 1.7 and max(ratios) >= 11.5
    assert "1.8-12x" in README
    assert f"{PB['current_scale']}" in README



def test_soc_runtime_and_convergence_numbers():
    n = SOC["by_scenario"]["nominal"]
    timing(r"EKF ([\d.]+) us, UKF", n["EKF-2RC"]["us_per_step_median"])
    timing(r"EKF [\d.]+ us, UKF ([\d.]+) us", n["UKF-2RC"]["us_per_step_median"])
    ie = SOC["by_scenario"]["init_err"]
    assert f"median {int(ie['EKF-2RC']['t_conv_s_median'])} s" in README
    assert f"median {int(ie['EKF+bias-2RC']['t_conv_s_median'])} s" in README
    assert f"({1e3 * SOC['sigma_v_used']:.1f} mV)" in README


def test_soc_worst_run_claim():
    """Worst run by RMSE is at 0 degC for every model-based filter in the nominal, sensor and
    capacity scenarios, except UKF nominal (10 degC US06)."""
    rows = list(csv.DictReader(open(ROOT / "results/soc/metrics.csv", encoding="utf-8")))
    for scen in ("nominal", "sensor", "capacity"):
        for f in ("EKF-1RC", "EKF-2RC", "UKF-2RC", "EKF+bias-2RC"):
            w = max((r for r in rows if r["scenario"] == scen and r["filter"] == f), key=lambda r: float(r["rmse"]))
            want = ("10", "US06") if (scen, f) == ("nominal", "UKF-2RC") else ("0", w["cycle"])
            assert (w["temp_c"], w["cycle"]) == want, (scen, f)
    assert "one exception: UKF nominal, worst at 10 °C US06" in README
