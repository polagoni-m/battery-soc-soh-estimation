"""README sections 8-12: every quoted number must match the committed results files."""
import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text(encoding="utf-8")
FLAT = " ".join(README.split())


def load(rel):
    return json.loads((ROOT / "results" / rel).read_text(encoding="utf-8"))


T, S, P, L = (load(f"{d}/summary.json") for d in ("thermal", "thermal_soc", "plating", "limits"))
F, X, C = load("fmu/summary.json"), load("fmu/external_checks.json"), load("c_b2b/thermal_limits.json")


def has(*texts):
    for t in texts:
        assert t in FLAT, t


def timing(pattern, value):
    """A run time depends on the machine and its load, so the README is held to its order of magnitude."""
    m = re.search(pattern, FLAT)
    assert m, pattern
    assert 0.1 < value / float(m.group(1)) < 10, (pattern, value)


def test_thermal_numbers():
    h, f, i = T["held_out"], T["fit"]["one_state"], T["identifiability"]
    has(f"baseline) | {h['mean_rmse_const_c']} °C", f"**{h['mean_rmse_1state_c']} °C**", f"model | {h['mean_rmse_2state_c']} °C",
        f"overpotential | {h['mean_rmse_1state_measured_overpotential_c']} °C", f"{h['error_reduction_vs_constant_pct']} %",
        f"{h['cycles_better_than_constant']} of {h['n_cycles']} cycles", f"{T['sensor_step_c']} °C step",
        f"Worst cycle: {h['worst_rmse_1state_c']} °C", f"error {h['peak_rise_bias_1state_c']} °C (mean absolute {h['peak_rise_mae_1state_c']} °C)",
        f"C = {f['c_j_per_k']} J/K (95 % interval ±{i['one_state']['c']['rel_ci95_pct']} %)",
        f"R = {f['r_k_per_w']} K/W (±{i['one_state']['r']['rel_ci95_pct']} %)", f"time constant {f['tau_s']} s")
    assert round(h["mean_rmse_1state_c"] - h["mean_rmse_2state_c"], 3) == 0.005 and "held-out gain, 0.005 °C" in FLAT
    g = T["fit"]["two_state"]
    has(f"training RMSE from {f['train_rmse_c']} to {g['train_rmse_c']} °C", f"training RMSE by {f['train_rmse_c'] - g['train_rmse_c']:.3f} °C")
    b = T["bare_cell_constants"]
    w, x = b["c_fixed_at_pack_value_r_refitted"], b["pack_c_and_r"]
    has(f"C is {b['fitted_over_pack_c']} times and R about 1/{round(b['pack_over_fitted_r'])} of", f"({b['pack_c_j_per_k']:g} J/K, {b['pack_r_k_per_w']:g} K/W)",
        f"R refitted ({w['r_k_per_w']} K/W) the held-out RMSE is {w['held_out_mean_rmse_c']} °C", f"values {x['held_out_mean_rmse_c']} °C")
    fam = i["two_state_equivalent_family"]
    has(f"from {min(fam['rcs'])} to {max(fam['rcs'])} K/W")
    assert fam["max_surface_difference_c"] <= 1.0e-12
    e = T["table_docv_dt"]["pairs"]
    has(f"mean {e['10-25C']['mean_mv_per_k']} mV/K for 10-25 °C, +{e['25-40C']['mean_mv_per_k']} mV/K for 25-40 °C")
    rows = list(csv.DictReader(open(ROOT / "results/thermal/temperature_validation.csv", encoding="utf-8")))
    has(f"rises up to {max(float(r['peak_rise_meas_c']) for r in rows)} °C", f"temperatures up to {T['max_logged_temp_c']} °C")


def test_coupling_numbers():
    v, z = T["voltage_rmse_mv_held_out"], T["voltage_rmse_mv_by_temp"]["0"]
    has(f"(isothermal) | {v['start_temperature']} mV | {z['start_temperature']} mV", f"**{v['coupled']} mV** | **{z['coupled']} mV**",
        f"| {v['measured_temperature']} mV | {z['measured_temperature']} mV")
    a, b = T["voltage_cycles_coupled_better_than_isothermal"].split("/")
    has(f"better on {a} of {b} cycles")
    r = next(r for r in csv.DictReader(open(ROOT / "results/thermal/voltage_coupling.csv", encoding="utf-8"))
             if r["temp_c"] == "0" and r["cycle"] == "US06")
    has(f"US06 at 0 °C: {r['rmse_mv_start_temperature']} to {r['rmse_mv_coupled']} mV")
    for t in ("25", "40"):
        w = T["voltage_rmse_mv_by_temp"][t]
        assert 0 < w["start_temperature"] - w["coupled"] < 1


def test_soc_temperature_numbers():
    a, b = (S["mean_rmse_pct"][f]["nominal"] for f in ("EKF-2RC", "EKF+bias-2RC"))
    has(f"surface temperature | {a['sensor']} % | {b['sensor']} %", f"**{a['model']} %** | **{b['model']} %**",
        *(f"stuck at {x} °C | {a[f'stuck_{x}']} % | {b[f'stuck_{x}']} %" for x in (0, 10, 25, 40)))
    m, c = S["mean_rmse_pct_by_actual_temp"]["EKF-2RC"], S["true_capacity_by_actual_temp"]["EKF-2RC"]
    has(f"read as 40 °C gives {m['0']['stuck_40']} % RMSE (EKF-2RC, {m['0']['sensor']} %",
        f"read as 0 °C gives {m['40']['stuck_0']} % ({m['40']['sensor']} %)", f"0 °C read as 40 °C: {c['0']['stuck_40']} %")
    has(f"10 °C cell read as 0 °C ({m['10']['stuck_0']} %) is worse off than a 40 °C cell read as 25 °C ({m['40']['stuck_25']} %)")


def test_limit_numbers():
    q, d, c = L["measured_hppc_pulses"], *(L["measured_hppc_pulses"][k] for k in ("discharge", "charge"))
    has(f"allows | {d['completed_and_allowed']} of {d['completed_pulses']} | {c['completed_and_allowed']} of {c['completed_pulses']}",
        f"refuses | {d['voltage_limited_and_refused']} of {d['voltage_limited_pulses']} | {c['voltage_limited_and_refused']} of {c['voltage_limited_pulses']}",
        f"RMSE | {d['end_voltage_rmse_mv']} mV | {c['end_voltage_rmse_mv']} mV",
        *(f"{x['current_error_pct_median_abs']} / {x['current_error_pct_p95_abs']} %" for x in (d, c)),
        f"{d['completed_and_allowed'] + c['completed_and_allowed']} of {d['completed_pulses'] + c['completed_pulses']} completed HPPC pulses",
        f"{d['voltage_limited_and_refused'] + c['voltage_limited_and_refused']} of {d['voltage_limited_pulses'] + c['voltage_limited_pulses']} voltage-limited",
        f"({d['end_voltage_rmse_mv_by_temp']['0']} mV RMSE, {d['end_voltage_max_abs_mv']} mV worst")
    w = q["voltage_limited_but_allowed"]
    assert len(w) == 4 and all(x["direction"] == "discharge" for x in w)
    ex = [100 * (x["predicted_10s_limit_a"] / x["peak_current_a"] - 1) for x in w]
    has(f"{round(100 * min(x['soc'] for x in w))}-{round(100 * max(x['soc'] for x in w))} % SOC",
        f"{min(x['duration_s'] for x in w)}-{max(x['duration_s'] for x in w)} s", f"{round(min(ex))}-{round(max(ex))} % above")
    z = L["horizon_prediction_held_out"]
    has(f"{z['2']['mean_rmse_mv']}, {z['10']['mean_rmse_mv']} and {z['30']['mean_rmse_mv']} mV")


def test_grid_and_margin_numbers():
    g, m, h = L["grid"], L["thermal_margin"], L["horizon_300s"]
    has(f"{g['n_limits']} limits", f"{g['max_voltage_excess_mv_at_limit']} mV; no SOC", f"| {g['limits_set_by_prediction']}; all {g['of_those_violated_2pct_above']} violate",
        *(f"{g[k]['above_1mv']} of {g[k]['of']} exceed" for k in ("closed_form", "fresh_limits_on_aged_cell")),
        *(f"up to {g[k]['max_mv']} mV" for k in ("closed_form", "fresh_limits_on_aged_cell")))
    assert max(g["max_soc_excess_pct_at_limit"], g["max_temp_excess_mk_at_limit"], g["max_charge_rate_excess_ma_at_limit"]) <= 0
    assert "temperature" not in g["binding"]
    b, r, cl, over = L["brute_force_scan"], m["heating_ratio"], m["closed_loop"], m["single_300s_limit_max_above_t_max_c"]
    has(f"{b['agree']} of {b['n_limits']} limits agree", f"(1/{b['current_steps']} of the rating)")
    has(f"at most {m['training_max_under_prediction_c']} °C on the *training*", f"subtracts {m['margin_used_c']} °C",
        f"shortfall is {m['held_out_max_under_prediction_c']} °C", f"| {r['training_worst']} times the heating", f"| {r['held_out_worst']} times (worst held-out",
        f"{r['held_out_cycles_above_training_worst']} of 15 held-out cycles exceed the training ratio of {r['training_worst']}",
        f"sets {h['binding']['temperature']} of {h['n_limits']} limits", f"to within {h['max_temp_excess_mk_at_limit']:.1f} mK")
    for k, x in cl.items():
        has(f"| {x['without_limiter']['bms_fault_time_s']} s | {x['margin_0.9C']['max_temp_c']} °C | {over[k]:.1f} °C |")
        assert x["margin_0C"] == x["margin_0.9C"] and x["margin_0.9C"]["max_temp_c"] < 55 and x["without_limiter"]["bms_fault"] == ["OT"]
    assert all(abs(x - 54.1) < 0.005 for x in h["end_temp_c_when_temperature_binds"])
    rows = [x for x in csv.DictReader(open(ROOT / "results/thermal/temperature_validation.csv", encoding="utf-8")) if x["split"] != "train"]
    rise = [float(x["peak_rise_meas_c"]) for x in rows if float(x["peak_rise_meas_c"]) > r["training_worst"] * float(x["peak_rise_1state_c"])]
    has(f"({min(rise)}-{max(rise)} °C)")
    a, b = L["closed_loop"]["without_limiter"], L["closed_loop"]["with_limiter"]
    has(f"{a['max_temp_c']} °C", f"fault at {a['bms_fault_time_s']} s after {a['net_energy_delivered_wh']} Wh", f"below {b['max_temp_c']} °C",
        f"delivers {b['net_energy_delivered_wh']} Wh")
    o = L["ageing_oxford"]
    has(f"{o['n_checkpoints']} Oxford checkpoints", f"1 + {o['growth_per_unit_fade']} (1 - SOH)", f"error {o['leave_one_cell_out_mae_of_ratio']}",
        f"low by {o['mean_underestimate_above_20pct_fade']}")


def test_plating_numbers():
    s, c, k = P["soc_at_zero_anode_potential"], P["charge_0_to_80pct"], P["mesh_and_model_check"]
    has(f"{100 * s['1C']:.1f} % SOC at 1C", f"{100 * s['1.5C']:.1f} % SOC at 1.5C", f"reaches {c['following_constant_current_estimate']['min_anode_potential_mv']} mV",
        f"takes {c['following_curve']['minutes']} min", f"Constant 1C takes {c['constant_1C']['minutes']:g} min and reaches {c['constant_1C']['min_anode_potential_mv']} mV",
        f"up to {max(v['SPMe']['max_potential_change_mv'] for v in k.values())} mV", f"{100 * k['1C']['SPMe']['crossing_soc']:.1f} % SOC, so DFN")
    low = min(x for d in P["min_anode_potential_mv_following_curve_from_soc"].values() for x in d.values())
    v = c["constant_1C"]["with_4p2V_cutoff"]
    mesh = [w[n] for w in k.values() for n in ("DFN_mesh_x2", "DFN_mesh_x3")]
    shift = max(abs(k["1C"]["DFN"]["crossing_soc"] - k["1C"][n]["crossing_soc"]) for n in ("DFN_mesh_x2", "DFN_mesh_x3"))
    has(f"keep {P['margin_mv']:g} mV in hand", f"lowest potential is {low} mV", f"ends at {100 * v['end_soc']:.1f} % SOC with a minimum of {v['min_anode_potential_mv']} mV",
        f"reaches 4.2 V at {100 * P['soc_at_4p2V_following_curve_from_soc']['0']:.1f} % SOC", f"the {P['usable_capacity_ah']} Ah",
        f"at most {max(m['max_potential_change_mv'] for m in mesh)} mV and the 1C crossing by {shift:.4f} SOC")
    assert s["0.4C"] is None and low > max(m["max_potential_change_mv"] for m in mesh)
    r = L["charge_limit_25C"]
    assert r["binding_soc_ranges"]["soh1_10s"] == [["current_rating", 0.01, 0.08], ["charge_rate_curve", 0.09, 0.99]]
    has("10 s charge limit from 9 % SOC upwards")
    assert r["binding_soc_ranges"]["soh0.8_10s"][-1] == ["voltage", 0.99, 0.99]
    v = r["limit_10s_a"]["soh1"]["0.5"]
    has(f"from {v['voltage_and_rating_only']:g} A to {v['with_curve']} A")


def test_c_and_fmu_numbers():
    has(f"{C['plant']['total_steps']} plant steps", f"{C['limits']['states']} limits", f"{C['limits']['temperature_bound']} of them set by the temperature limit",
        f"over {F['total_steps']} steps")
    timing(r"plant step takes ([\d.]+) ns", C["plant"]["c_ns_per_step_median"])
    timing(r"one limit ([\d.]+) us", C["limits"]["c_us_per_limit_mean"])
    assert max(v for k, v in {**C["plant"], **C["limits"], **F}.items() if k.startswith("max_abs")) == 0.0
    assert F["fmpy_validation_problems"] == [] and X["fmuCheck"]["checker_summary"] == ["0 Warning(s)", "0 Error(s)"]
    has(f"Checker {X['fmuCheck']['version']}", X["fmusim"]["version"], f"all {X['fmusim']['points_compared']} points")
