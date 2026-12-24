# Design notes

## What it does

This repository builds a Li-ion cell model and a set of state estimators from published lab
measurements, then checks ports of the same logic in C99 and Simulink against the Python
reference. The LG 18650HG2 data (McMaster, CC BY 4.0) is used for the OCV curve, 1RC/2RC
equivalent-circuit identification, held-out voltage validation and SOC filtering; the Oxford
Battery Degradation Dataset 1 (ODbL 1.0) is used for capacity-fade estimation and end-of-life
prediction. A one-state thermal model is fitted to the LG surface temperature and coupled to the
circuit; current and power limits are computed from the coupled model. The 6-series pack, its thermal model, precharge circuit and all fault injections
for the BMS logic are simulated. No cells were tested and nothing runs on an embedded target.

## How it works

```mermaid
flowchart LR
  RAW[Raw LG HG2 + Oxford files<br/>scripts/fetch_data.py, SHA-256 checked] --> LOAD[batt/data.py<br/>load, sign flip, 1 Hz bins]
  LOAD --> OCV[batt/ocv.py<br/>C/20 branch average,<br/>rest-point correction]
  LOAD --> HPPC[batt/ecm.py<br/>HPPC windows, per-pulse fit]
  OCV --> HPPC
  HPPC --> REF[batt/ecm.py<br/>refine_on_cycles on Mixed1/Mixed2]
  REF --> VAL[scripts/run_ecm.py<br/>held-out UDDS/HWFET/LA92/US06]
  REF --> EST[batt/estimators.py<br/>CC, EKF, UKF, EKF+bias]
  EST --> SOCR[scripts/run_soc.py]
  REF --> PACK[batt/pack.py + batt/bms.py<br/>scripts/run_bms.py]
  REF --> GEN[scripts/gen_c_tables.py<br/>c/include/cell_tables.h]
  GEN --> C[c/src/batt_ekf.c, c/src/bms.c]
  C --> B2B[scripts/run_c_b2b.py]
  EST --> B2B
  PACK --> B2B
  REF --> ML[scripts/export_matlab_refs.py<br/>matlab/run_simulink_b2b.m]
  REF --> PB[scripts/run_pybamm.py<br/>SPM / SPMe, Chen2020]
  LOAD --> TH[batt/thermal.py<br/>scripts/run_thermal.py]
  REF <--> TH
  TH --> TSOC[scripts/run_thermal_soc.py]
  TH --> LIM[batt/limits.py<br/>scripts/run_limits.py]
  PL[scripts/run_plating.py<br/>DFN, Chen2020] --> LIM
  TH --> CT[c/src/batt_thermal.c, batt_limits.c<br/>scripts/run_c_thermal_b2b.py]
  LIM --> CT
  CT --> FMU[scripts/build_fmu.py<br/>scripts/run_fmu.py]
  LOAD --> SOH[batt/soh.py + scripts/run_soh.py<br/>features, ridge, RLS, EOL]
```

Walk-through:

1. **Data** ([`batt/data.py`](../batt/data.py), [`scripts/fetch_data.py`](../scripts/fetch_data.py),
   [`data/manifest.json`](../data/manifest.json)). Files are fetched into `$BATT_DATA` and checked
   against the manifest hashes. The loader flips the LG current sign so that positive current is
   discharge everywhere. `resample_1hz` bin-averages the 10 Hz records onto a 1 s grid, keeping the
   Ah throughput of each bin.
2. **OCV** ([`batt/ocv.py`](../batt/ocv.py)). The C/20 discharge and charge branches are mapped onto
   SOC by their own Ah throughput and averaged; `OcvTable.corrected` then shifts each temperature row
   through the rested voltages measured in the HPPC test. The result is a 201-point table per
   temperature ([`results/ecm/ocv_table.json`](../results/ecm/ocv_table.json)).
3. **ECM identification** ([`batt/ecm.py`](../batt/ecm.py)). `find_hppc_windows` cuts one window per
   SOC level, `fit_window` fits R0, R_j, tau_j by least squares on a 0.1 s grid, and `identify`
   collects them into (temperature x SOC) tables. `refine_on_cycles` then rescales those tables per
   temperature on the two training drive cycles (Mixed1, Mixed2) only.
4. **Validation** ([`scripts/run_ecm.py`](../scripts/run_ecm.py)). Open-loop simulation of the 15
   held-out drive cycles from full charge; per-cycle RMSE in
   [`results/ecm/validation.csv`](../results/ecm/validation.csv).
5. **SOC estimation** ([`batt/estimators.py`](../batt/estimators.py),
   [`scripts/run_soc.py`](../scripts/run_soc.py)). Coulomb counting, EKF (1RC and 2RC), UKF (2RC) and
   an EKF with a current-bias state, each run on five scenarios (nominal, initial error, sensor bias
   and noise, capacity error, all combined).
6. **BMS** ([`batt/bms.py`](../batt/bms.py), [`batt/pack.py`](../batt/pack.py),
   [`scripts/run_bms.py`](../scripts/run_bms.py)). A STANDBY/PRECHARGE/RUN/FAULT state machine with
   debounced, latched faults, current derating and passive balancing, driving a simulated 6S pack.
7. **C99 port** ([`c/`](../c)). [`scripts/gen_c_tables.py`](../scripts/gen_c_tables.py) writes the
   identified tables into [`c/include/cell_tables.h`](../c/include/cell_tables.h);
   [`scripts/run_c_b2b.py`](../scripts/run_c_b2b.py) replays the same inputs through the C tools and
   the Python reference and compares every sample.
8. **Simulink** ([`matlab/`](../matlab)). [`matlab/build_model.m`](../matlab/build_model.m) builds
   `batt_ekf_sim.slx` from MATLAB Function blocks that call
   [`matlab/ecm_step.m`](../matlab/ecm_step.m) and [`matlab/ekf_step.m`](../matlab/ekf_step.m);
   [`matlab/run_simulink_b2b.m`](../matlab/run_simulink_b2b.m) compares the result with Python.
9. **Physics comparison** ([`scripts/run_pybamm.py`](../scripts/run_pybamm.py)). PyBaMM SPM and SPMe
   with the Chen2020 parameter set, driven by the capacity-scaled HG2 current.
10. **SOH and EOL** ([`batt/soh.py`](../batt/soh.py), [`scripts/run_soh.py`](../scripts/run_soh.py)).
    Pseudo-OCV features, ridge and RLS capacity estimators and three EOL predictors, all evaluated
    leave-one-cell-out.

11. **Thermal model and coupling** ([`batt/thermal.py`](../batt/thermal.py),
    [`scripts/run_thermal.py`](../scripts/run_thermal.py)). Heat comes from the 2RC model at the predicted
    temperature, so fit and heat are iterated to a fixed point. Fit on Mixed1/Mixed2, open-loop check on
    the 15 held-out cycles. Ambient is the first sample of each file. The HPPC temperature is not
    used for fitting: at 0, 10 and 40 °C it contains excursions towards room temperature that are not
    self-heating.
12. **Temperature faults** ([`scripts/run_thermal_soc.py`](../scripts/run_thermal_soc.py)). The filters of
    step 5 with measured, modelled and stuck temperature inputs.
13. **Charge-rate curve** ([`scripts/run_plating.py`](../scripts/run_plating.py)). DFN anode potential,
    then an iteration that lowers the curve until charges along it stay above 0 V.
14. **Limits** ([`batt/limits.py`](../batt/limits.py), [`scripts/run_limits.py`](../scripts/run_limits.py)).
    Bisection on the coupled model; checks on a finer plant, HPPC pulses, held-out cycles and in closed loop.
15. **C99 plant, limiter and FMU** ([`scripts/run_c_thermal_b2b.py`](../scripts/run_c_thermal_b2b.py),
    [`scripts/build_fmu.py`](../scripts/build_fmu.py), [`scripts/run_fmu.py`](../scripts/run_fmu.py)).

## Key equations

Sign convention: current $I > 0$ is discharge, SOC is in 0..1, $Q$ is capacity in Ah, $\Delta t$
is the step in seconds.

**Thevenin model, exact zero-order-hold discretisation** ([`batt/ecm.py`](../batt/ecm.py),
`simulate`; same form in `c/src/batt_ekf.c` and `matlab/ecm_step.m`):

$$
\mathrm{SOC}_{k+1} = \mathrm{SOC}_k - \frac{\Delta t\, I_k}{3600\, Q},\qquad
v_{j,k+1} = a_j v_{j,k} + R_j (1 - a_j) I_k,\qquad a_j = e^{-\Delta t/\tau_j}
$$

$$
V_k = \mathrm{OCV}(\mathrm{SOC}_k, T) - R_0 I_k - \sum_j v_{j,k}
$$

$R_0$ is the series resistance, $R_j, \tau_j$ the resistance and time constant of RC branch $j$
(one or two branches), all bilinear lookups over temperature $T$ and SOC (`EcmParams.lookup`).

**Step response used to check the simulator** ([`batt/ecm.py`](../batt/ecm.py), `step_response`):

$$
\Delta V(t) = -I \Big(R_0 + \sum_j R_j \big(1 - e^{-t/\tau_j}\big)\Big)
$$

**Combined OCV model** ([`batt/ocv.py`](../batt/ocv.py), `_basis` / `fit_parametric`), fitted only to
report how well a 5-term analytic curve matches the table:

$$
\mathrm{OCV}(s) = k_0 + \frac{k_1}{s} + k_2 s + k_3 \ln s + k_4 \ln(1 - s)
$$

**EKF measurement update** ([`batt/estimators.py`](../batt/estimators.py), `EKF.step`). State
$x = [\mathrm{SOC}, v_1, \dots, v_n]$ (plus current bias $b$ in the augmented filter, where $I$ is
replaced by $I - b$):

$$
C = \Big[\tfrac{\partial \mathrm{OCV}}{\partial \mathrm{SOC}},\ -1, \dots, -1\ (,\ R_0)\Big],\quad
S = C P C^\top + \sigma_v^2,\quad K = P C^\top / S
$$

$$
x \leftarrow x + K\,(V - h(x)),\qquad P \leftarrow P - K C P
$$

then the prediction $x \leftarrow f(x)$, $P \leftarrow A P A^\top + Q_k$ with $A$ the Jacobian of the
model above. $\sigma_v$ is set to the 2RC model's mean voltage RMSE on the training cycles. The UKF
(`UKF.step`) uses the same $f$ and $h$ with scaled sigma points ($\alpha = 1, \beta = 2, \kappa = 0$).

**Ridge capacity regression** ([`batt/soh.py`](../batt/soh.py), `Ridge.fit`), on standardised
features $Z$ with intercept $\bar y$:

$$
w = \big(Z^\top Z + \alpha N I\big)^{-1} Z^\top (y - \bar y)
$$

**Scalar RLS with forgetting** ([`batt/soh.py`](../batt/soh.py), `ScalarRLS.update`), capacity
$\theta$ from $y = \Delta\mathrm{Ah}$ and $x = \Delta\mathrm{SOC}$:

$$
k = \frac{p x}{\lambda + x p x},\qquad \theta \leftarrow \theta + k (y - x\theta),\qquad
p \leftarrow \frac{p - k x p}{\lambda}
$$

**Power-law fade and EOL** ([`batt/soh.py`](../batt/soh.py), `fit_power_law`, `map_power_law`,
`power_law_eol`):

$$
1 - \mathrm{SOH}(n) = a \left(\frac{n}{1000}\right)^b,\qquad
n_\mathrm{EOL} = 1000 \left(\frac{1 - \mathrm{SOH}_\mathrm{thr}}{a}\right)^{1/b}
$$

with $\mathrm{SOH}_\mathrm{thr} = 0.8$. `map_power_law` fits $(\ln a, b)$ under a Gaussian prior
learnt from the training cells.

**Dissipated heat over one step** ([`batt/thermal.py`](../batt/thermal.py), `step_heat`; same in
`c/src/batt_thermal.c`). With $e_j = v_j - R_j I$ at the start of the step and $a_j = e^{-\Delta t/\tau_j}$:

$$
q = R_0 I^2 + \sum_j \Big[ R_j I^2 + \frac{2 I e_j \tau_j (1 - a_j)}{\Delta t}
  + \frac{e_j^2 \tau_j (1 - a_j^2)}{2 R_j \Delta t} \Big]
$$

the exact step average of $R_0 I^2 + \sum_j v_j^2 / R_j$. Over any record, $\int I(\mathrm{OCV} - V)\,dt$ equals
this heat plus the energy left in the RC branches (tested).

**One-state thermal model** (`OneState`): $C\dot T = q - (T - T_a)/R$, so with $a = e^{-\Delta t/(RC)}$

$$
T_{k+1} = T_a + a\,(T_k - T_a) + R (1 - a)\, q_k
$$

**Why two states cannot be identified** (`TwoState.identifiable`). Heat enters the core, the sensor is
on the surface:

$$
\frac{T_s - T_a}{q} = \frac{R_{sa}}{C_s C_c R_{cs} R_{sa}\, s^2 + (C_c R_{cs} + C_c R_{sa} + C_s R_{sa})\, s + 1}
$$

Three coefficients, four parameters: a one-dimensional family has the same surface response.

**Limit** ([`batt/limits.py`](../batt/limits.py), `Limiter.limit`): the largest $I \le I_\mathrm{rating}(T)$ such that,
for constant $I$ and all samples $0 \le t \le H$, $V \ge V_\min$ (or $\le V_\max$), SOC stays in range,
$T \le T_\max - T_\mathrm{margin}$ and, for charging, $|I| \le Q\, c(\mathrm{SOC})$ with $c$ the charge-rate curve.
Power is that current times the lowest predicted voltage. The one-shot formula it is compared with
(`Limiter.closed_form`) is

$$
I = \frac{\mathrm{OCV} - \sum_j e^{-H/\tau_j} v_j - V_\mathrm{lim}}
         {R_0 + \sum_j R_j (1 - e^{-H/\tau_j}) + \frac{H}{3600 Q} \frac{\partial \mathrm{OCV}}{\partial \mathrm{SOC}}}
$$

**Ageing**: $R = R_\mathrm{fresh}\,(1 + g\,(1 - \mathrm{SOH}))$, $Q = \mathrm{SOH}\cdot Q_\mathrm{fresh}$, with $g$ from the Oxford cells.

## Design choices

- **Lookup tables over analytic fits** for OCV and R/tau, because tables port directly to C and to
  a Simulink lookup, and the analytic OCV model leaves a larger error against the measured curve
  (see the README, section 1).
- **Two-stage identification (HPPC, then drive-cycle rescaling) over HPPC alone**, because 10 s
  pulses do not excite the slow polarisation that builds up during driving; the HPPC-only numbers
  stay in the results so the gap is visible.
- **Rescaling on separate training cycles over fitting on the test cycles**, so the 15 validation
  cycles are never seen by any fit, including the filter noise setting.
- **1 Hz bin averages over the raw 10 Hz samples** for all drive-cycle work, because that is a
  typical BMS SOC task rate; the consequence is that R0 is a 1 s resistance.
- **Exact ZOH discretisation over forward Euler** for the RC branches, so the same equations hold
  at 0.1 s (identification) and 1 s (filters) without step-size error.
- **Bias-augmented EKF over a larger process noise**, because a constant current offset is a
  deterministic error that a white-noise model cannot remove.
- **One thermal state over two**, because the second lowers the *training* RMSE by 0.003 °C, far less than the
  sensor step, and its parameters cannot be identified from the surface. The held-out result was not the criterion.
- **Dissipation as heat source, no entropic term**, because the OCV tables at the four temperatures imply
  dOCV/dT of inconsistent sign: they are separate slow tests, each normalised by its own capacity.
- **Temperature margin from training error over held-out error**, so the held-out cycles stay a check. It
  covers the model error of single cycles, not a plant that heats up faster by a constant factor; the 50-55 °C
  derating with a measured temperature covers that in closed loop.
- **Direction passed to the limiter's prediction, not read from the current's sign**, because a zero-current
  check inside a charge request must be judged by the charge limits. A cell below the 5 % discharge floor can
  still be charged.
- **Self-consistent charge-rate curve over reading rates off constant-current runs**, because the
  latter lets the electrode go below 0 V when the charge follows it. The curve keeps 5 mV, which is more than the
  effect of the mesh (0.33 mV) and of the 10 s current profile.
- **DFN over SPMe for the anode potential**, because they disagree near the threshold.
- **Python as the single reference**, with C and Simulink compared to it sample by sample, over
  separate implementations validated only against data; differences then point at the port, not
  at the model.
- **Leave-one-cell-out for every SOH and EOL model** (including the population prior), over a
  random checkpoint split, because checkpoints from the same cell are strongly correlated.

## Limits and assumptions

- Offline analysis of published data plus simulation. The C code was compiled and run on a PC;
  its per-step time is a host figure, not a microcontroller figure.
- One HG2 cell per temperature; no cell-to-cell variation or ageing in the ECM.
- The SOC reference is the tester's own Coulomb count normalised by the C/20 capacity, so it
  shares any error in that normalisation.
- No hysteresis state and no current-dependent resistance in the ECM; the model is weakest below 10 % SOC, at high C-rate and at 0 °C.
- The ridge penalty of the stage-2 refinement was set once, without a separate validation split.
- SOH uses 8 cells of one chemistry ageing under one condition; the features need a slow
  pseudo-OCV charge.
- The BMS thresholds are illustrative, not from a datasheet; the pack, thermal model, precharge
  circuit and faults are simulated; there is no functional-safety analysis.
- Temperature above about 41 °C is outside the data: resistances are held at their 40 °C values and the
  thermal model is extrapolated. Rises in the data stay below 5 °C.
- The thermal R and C are effective values of an instrumented cell in its rig: C = 118.74 J/K is 2.64 times and
  R = 2.077 K/W about 1/7 of the bare-cell values in `batt/pack.py` (45 J/K, 15 K/W). Clamps, leads, airflow or
  a sensor that reads low could each cause this, and the data cannot tell which. C fixed at 45 J/K gives 0.287 °C
  held-out RMSE instead of 0.205 °C. Closed-loop and 300 s temperatures belong to that rig; a bare cell heats faster.
- Grid, ageing and closed-loop checks of the limits use the limiter's own equations as the plant; the
  measured checks are the HPPC pulses (used in stage-1 identification) and the held-out cycles.
- Resistance growth and the charge-rate curve come from other cells.
- The PyBaMM parameters describe a different cell (LG M50), so that comparison is about model
  structure, not a parameterised electrochemical model of the HG2.

## Where the numbers come from

Run `python scripts/run_all.py` after `python scripts/fetch_data.py` to regenerate everything except
the Simulink file. [`tests/test_readme_numbers.py`](../tests/test_readme_numbers.py) (sections 1-7) and
[`tests/test_readme_thermal.py`](../tests/test_readme_thermal.py) (sections 8-12) check the README numbers against
these files; run times are checked to within a factor of 10, because they depend on the machine and its load.
`results/fmu/external_checks.json` is written by `run_fmu.py --external`, which needs the two FMI tools
(`FMUCHECK` and `FMUSIM` point to them) and is not part of `run_all.py`.

| Result | Script | Output file |
|---|---|---|
| OCV table, HPPC fit RMSE, held-out voltage RMSE (1RC/2RC) | [`scripts/run_ecm.py`](../scripts/run_ecm.py) | [`results/ecm/summary.json`](../results/ecm/summary.json), [`results/ecm/validation.csv`](../results/ecm/validation.csv) |
| SOC RMSE per filter and scenario, convergence, Python runtime | [`scripts/run_soc.py`](../scripts/run_soc.py) | [`results/soc/summary.json`](../results/soc/summary.json), [`results/soc/metrics.csv`](../results/soc/metrics.csv) |
| SOH MAE, EOL error | [`scripts/run_soh.py`](../scripts/run_soh.py) | [`results/soh/summary.json`](../results/soh/summary.json), [`results/soh/rul.csv`](../results/soh/rul.csv) |
| BMS scenario timings, balancing study | [`scripts/run_bms.py`](../scripts/run_bms.py) | [`results/bms/summary.json`](../results/bms/summary.json) |
| C vs Python differences, C runtime | [`scripts/run_c_b2b.py`](../scripts/run_c_b2b.py) `--full` | [`results/c_b2b/summary.json`](../results/c_b2b/summary.json) |
| Simulink vs Python differences | [`matlab/run_simulink_b2b.m`](../matlab/run_simulink_b2b.m) | [`results/matlab/summary.json`](../results/matlab/summary.json) |
| SPM / SPMe vs 2RC ECM | [`scripts/run_pybamm.py`](../scripts/run_pybamm.py) | [`results/pybamm/summary.json`](../results/pybamm/summary.json) |
| Thermal fit, held-out temperature and coupled voltage RMSE | [`scripts/run_thermal.py`](../scripts/run_thermal.py) | [`results/thermal/summary.json`](../results/thermal/summary.json), [`results/thermal/temperature_validation.csv`](../results/thermal/temperature_validation.csv), [`results/thermal/voltage_coupling.csv`](../results/thermal/voltage_coupling.csv) |
| SOC RMSE per temperature input | [`scripts/run_thermal_soc.py`](../scripts/run_thermal_soc.py) | [`results/thermal_soc/summary.json`](../results/thermal_soc/summary.json) |
| Anode potential, charge-rate curve | [`scripts/run_plating.py`](../scripts/run_plating.py) | [`results/plating/summary.json`](../results/plating/summary.json) |
| Limits: grid, pulses, horizons, margin, closed loop | [`scripts/run_limits.py`](../scripts/run_limits.py) | [`results/limits/summary.json`](../results/limits/summary.json), CSV files beside it, [`results/soh/resistance_growth.csv`](../results/soh/resistance_growth.csv) |
| C coupled cell and limiter vs Python | [`scripts/run_c_thermal_b2b.py`](../scripts/run_c_thermal_b2b.py) `--full` | [`results/c_b2b/thermal_limits.json`](../results/c_b2b/thermal_limits.json) |
| FMU vs Python, FMI tool checks | [`scripts/run_fmu.py`](../scripts/run_fmu.py) `--full --external` | [`results/fmu/summary.json`](../results/fmu/summary.json), [`results/fmu/external_checks.json`](../results/fmu/external_checks.json) |
