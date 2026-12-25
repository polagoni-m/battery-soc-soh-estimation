# battery-soc-soh-estimation

[![ci](https://github.com/polagoni-m/battery-soc-soh-estimation/actions/workflows/ci.yml/badge.svg)](https://github.com/polagoni-m/battery-soc-soh-estimation/actions/workflows/ci.yml)

Li-ion cell modelling, SOC and SOH estimation, and BMS logic, built and evaluated offline on
public lab data: 1RC/2RC equivalent-circuit models identified on LG 18650HG2 HPPC tests and
validated on held-out drive cycles at 0-40 °C; Coulomb counting, EKF, UKF and a bias-augmented
EKF under sensor faults; a reduced-order thermal model coupled both ways to the cell model, and
predictive current and power limits built on it; capacity-fade estimation and end-of-life prediction on the Oxford
degradation data with a leave-one-cell-out split; a BMS state machine on a simulated 6-series
pack; a portable C99 port of the EKF and BMS checked back-to-back against Python; a Simulink
model checked against Python; an FMI 2.0 co-simulation FMU of the electro-thermal cell; and PyBaMM
physics-model studies.

Headline results: **19.22 mV** mean voltage RMSE on 15 held-out drive cycles at 0-40 °C (2RC refined);
**0.83 %** SOC RMSE for the bias-augmented EKF under a +100 mA sensor bias (Coulomb counting 5.16 %);
**0.205 °C** mean surface-temperature RMSE on the same held-out cycles, predicted from current and the start
temperature (0.818 °C if it is held constant); **0.42 %** SOH MAE leave-one-cell-out; the C99 EKF
matches Python to 4.4e-16 in SOC.

![SOC estimate under combined faults](results/soc/soc_demo.gif)

*UDDS at 25 °C (held-out cycle). Filters started 53 min into the cycle with a 30 % SOC error,
a +100 mA current-sensor bias and a 10 % capacity error; Coulomb counting never recovers.*

## Architecture

```mermaid
flowchart LR
  subgraph data[Public data, not committed]
    LG[LG HG2 cell tests<br/>C/20, HPPC, drive cycles<br/>0/10/25/40 °C, CC BY 4.0]
    OX[Oxford degradation set<br/>8 cells, ageing to ~8000 cycles<br/>ODbL 1.0]
  end
  LG --> OCV[OCV-SOC table<br/>C/20 branch average<br/>+ HPPC rest points]
  LG --> ID[Stage 1: HPPC pulse fits<br/>1RC / 2RC per SOC, T]
  OCV --> ID
  ID --> REF[Stage 2: rescale tables<br/>on Mixed1+Mixed2 only]
  REF --> VAL[Validation: UDDS, HWFET,<br/>LA92, US06 held out]
  REF --> EST[SOC: CC, EKF, UKF,<br/>EKF+bias]
  REF --> BMS[BMS state machine<br/>+ 6S pack simulator]
  REF --> CGEN[cell_tables.h generator]
  CGEN --> C[C99 EKF + BMS<br/>no malloc]
  EST <-->|back-to-back| C
  BMS <-->|back-to-back| C
  EST <-->|back-to-back| SL[Simulink model<br/>MATLAB Function blocks]
  REF --> PB[PyBaMM SPM/SPMe<br/>Chen2020 comparison]
  REF <-->|heat / temperature| TH[One-state thermal model<br/>fit on Mixed1+Mixed2]
  TH --> LIM[2/10/30 s current and<br/>power limits]
  DFN[PyBaMM DFN<br/>anode potential] --> LIM
  OX -->|resistance growth| LIM
  TH --> FMU[C99 plant and limiter<br/>FMI 2.0 FMU]
  LIM --> FMU
  OX --> SOH[SOH: ICA/partial-charge<br/>features, ridge, RLS]
  OX --> RUL[EOL / RUL prediction<br/>leave-one-cell-out]
```

| Folder | Contents |
|---|---|
| `batt/` | Python reference: `data`, `ocv`, `ecm`, `estimators`, `thermal`, `limits`, `soh`, `bms`, `pack` |
| `scripts/` | `fetch_data.py`, one `run_*.py` per study, `run_all.py`, `gen_c_tables.py`, `build_fmu.py`, `export_matlab_refs.py` |
| `c/` | C99 EKF (`batt_ekf.c`), BMS (`bms.c`), coupled cell (`batt_thermal.c`) and limiter (`batt_limits.c`), FMU wrapper (`fmu/`), generated tables, replay tools, C unit tests, Makefile |
| `matlab/` | Simulink model `batt_ekf_sim.slx`, the script that builds it, MATLAB EKF/ECM functions, comparison runner |
| `results/` | Every number and plot quoted below (JSON/CSV/PNG) |
| `tests/` | pytest suite (synthetic-truth tests + checks of committed results and of this README) |

## Data

| Dataset | Used for | Licence | Committed? |
|---|---|---|---|
| **LG 18650HG2 Li-ion Battery Data**, P. Kollmeyer, C. Vidal, M. Naguib, M. Skells, McMaster University, Mendeley Data, [doi:10.17632/cp3473x7xv.3](https://doi.org/10.17632/cp3473x7xv.3). 3 Ah cell; C/20, HPPC, UDDS/HWFET/LA92/US06/Mixed cycles at 0, 10, 25, 40 °C. | OCV, ECM and thermal identification and validation, SOC filters, pulse limits | CC BY 4.0 | No (32 files, 48 MB fetched with SHA-256 check). Two small derivatives in `data/derived/` (see its README for the changes made). |
| **Oxford Battery Degradation Dataset 1**, C. Birkl, D. Howey, University of Oxford, [doi:10.5287/bodleian:KO2kdmYGg](https://doi.org/10.5287/bodleian:KO2kdmYGg); see also C. R. Birkl, *Diagnosis and Prognosis of Degradation in Lithium-Ion Batteries*, PhD thesis, Oxford, 2017. 8 Kokam 740 mAh pouch cells, Artemis urban drive-cycle ageing at 40 °C, 1C and pseudo-OCV characterisation every 100 cycles. | SOH, end-of-life, resistance growth | ODbL 1.0 (contents DbCL 1.0) | No. Extracted per-checkpoint tables in `results/soh/` are shared under ODbL 1.0 (`results/soh/DATA-LICENCE.md`). |
| **PyBaMM "Chen2020" parameter set**: C.-H. Chen et al., *J. Electrochem. Soc.* 167, 080534 (2020), LG M50 21700 cell. | Physics-model comparison, anode-potential charge limit | PyBaMM is BSD-3-Clause | Used through the `pybamm` package. |

The reference SOC is the tester's own Coulomb count (0.1 % of full-scale current accuracy),
normalised by the C/20 capacity at each temperature (2.5961 Ah at 0 °C, 2.7782 Ah at 25 °C).

## How to run

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
make -C c all test                 # C99 build with gcc -Werror, C unit tests
python -m pytest -q                # no raw data needed

python scripts/fetch_data.py       # ~48 MB LG files + 266 MB Oxford file into ~/data/battery
python scripts/run_all.py          # regenerates everything in results/ except the two files named below
```

`results/matlab/` needs MATLAB (below); `results/fmu/external_checks.json` needs the two FMI tools:
`FMUCHECK=<fmuCheck.linux64> FMUSIM=<fmusim> python scripts/run_fmu.py --full --external`.

Simulink comparison (needs MATLAB R2026b with Simulink and a supported C compiler for MATLAB
Function blocks; not run in CI, its committed result file is checked by pytest):

```bash
python scripts/export_matlab_refs.py          # writes matlab/work/ (inputs + Python reference)
matlab -batch "cd matlab; run_simulink_b2b"   # builds batt_ekf_sim.slx, simulates, writes results/matlab/summary.json
```

## Results

### 1. Cell model (LG HG2)

OCV-SOC: the C/20 charge and discharge branches are averaged (half-gap 24.1 mV at 25 °C between
10 and 90 % SOC) and then shifted through the voltages measured after the 1 h rests of the HPPC
test. A 5-term analytic "combined" OCV model fits the curve to 13.41 mV RMSE at 25 °C, 4.25 mV with
4 extra polynomial terms; the models use the 201-point table.

Identification: 44 HPPC SOC levels (10-12 per temperature) are fitted by least squares on a
0.1 s grid (samples in the first 1 s after a current step are excluded, so R0 is a 1 s
resistance). Median window fit RMSE: 5.54 mV (1RC), 3.95 mV (2RC). Stage 2 rescales the tables of
each temperature on the two training cycles Mixed1 and Mixed2 only.

Terminal-voltage RMSE on the **15 held-out drive cycles** (UDDS, HWFET, LA92, US06 at 4
temperatures; the 25 °C HWFET file contains only a rest period and is skipped), simulated
open-loop at 1 Hz from a full charge:

| Model | mean RMSE, all samples | mean RMSE, SOC > 10 % |
|---|---|---|
| 1RC, HPPC only | 39.23 mV | 25.45 mV |
| 2RC, HPPC only | 50.55 mV | 26.34 mV |
| 1RC, HPPC + drive-cycle refinement | 21.21 mV | 18.49 mV |
| **2RC, HPPC + drive-cycle refinement** | **19.22 mV** | **16.4 mV** |
| 2RC, HPPC only, OCV without the rest-point correction | 43.97 mV | |

By temperature (2RC refined): 30.35 mV at 0 °C, 21.04 mV at 10 °C, 14.26 mV at 25 °C, 9.98 mV at
40 °C. Per-cycle numbers: `results/ecm/validation.csv`.

![held-out US06](results/ecm/validation_us06_25C.png)

What this shows: 10 s HPPC pulses alone do not identify the slow polarisation that builds up
over minutes of driving; with HPPC-only parameters the 2RC model is *worse* than the 1RC model
on full cycles, because its slow branch extrapolates badly below 10 % SOC. Rescaling on two
training cycles fixes most of that. The largest remaining errors are at the end of discharge
and in US06 (current peaks near 18 A, about 6C): the worst held-out cycle is US06 at 0 °C
(57.16 mV for the refined 2RC).

### 2. SOC estimation

Filters use the refined 2RC (or 1RC) model, run at 1 Hz on the 15 held-out cycles. Measurement
noise for every filter is set to the model's mean RMSE on the *training* cycles (14.2 mV).
Mean SOC RMSE over the 15 cycles, in % SOC:

| Scenario | CC | EKF-1RC | EKF-2RC | UKF-2RC | EKF+bias-2RC |
|---|---|---|---|---|---|
| nominal | 0.03 | 1.0 | 1.42 | 1.09 | 0.83 |
| 30 % initial error, started mid-cycle under load | 30.0 | 1.22 | 1.22 | 1.22 | 1.76 |
| +100 mA bias, 50 mA / 5 mV noise | 5.16 | 2.12 | 1.96 | 1.93 | 0.83 |
| capacity 10 % too high | 5.16 | 2.12 | 2.78 | 2.76 | 1.14 |
| all of the above | 29.65 | 1.4 | 1.57 | 1.57 | 1.79 |

Worst single cycle (max |error|) and convergence are in `results/soc/summary.json`; e.g. with a
30 % initial error the EKF-2RC came within ±2 % and held it for at least 600 s on 15 of 15 cycles, after a
median 102 s; two US06 cycles later left the band, reaching 2.2 % (10 °C) and 3.4 % (0 °C). Python
runtime per step (median, nominal scenario): EKF 35.6 us, UKF 106.2 us; the C EKF takes 91.4 ns
per step. All three timings are from the run that wrote the committed results, on the host PC
(x86-64, gcc -O2 for C; not a microcontroller figure); they change with machine and load, unlike
the accuracy numbers, which a rerun reproduces exactly.

Where each fails, from the per-cycle table:
- **Coulomb counting** is the reference itself when the current is clean (0.03 %, the half-sample
  offset of the 1 Hz bins) and has no way to correct an initial error, a bias or a wrong capacity.
- **EKF/UKF without a bias state** pull the estimate back towards the voltage, but a constant
  current bias still leaves 2 % mean error, because the filter treats it as process noise.
- **UKF vs EKF-2RC**: the UKF is at most 0.33 % better in mean RMSE (nominal case) and equal
  within 0.03 % in the others. The OCV curve is smooth enough at 1 Hz that the sigma-point transform
  buys little; it costs about 3x the runtime.
- **EKF+bias** removes the sensor bias (0.83 % mean) and also absorbs most of the capacity error,
  but it converges slowly from a large initial error (median 533 s), because SOC and bias are only
  weakly separable over a short window.
- 2RC filters are not more accurate than 1RC ones in SOC, although the 2RC model is more accurate
  in voltage. The worst single run (highest SOC RMSE) of every model-based filter in the nominal,
  sensor and capacity scenarios is a 0 °C cycle (one exception: UKF nominal, worst at 10 °C US06),
  matching where the model error is largest.

![SOC traces](results/soc/soc_udds_25C.png)

### 3. SOH and end of life (Oxford, leave-one-cell-out)

519 checkpoints from 8 cells (1C capacity 456-739 mAh). Each estimator is fitted on 7 cells and
tested on the eighth.

| Capacity estimator | MAE | MAE in SOH | max error (excluding 2 anomalous checkpoints) |
|---|---|---|---|
| Ridge on 4 pseudo-OCV features (partial charge 3.60-3.95 V, ICA peak height/position, ICA area) | 3.08 mAh | 0.42 % | 27.0 mAh |
| Linear on the partial-charge capacity only | 8.04 mAh | 1.1 % | 25.72 mAh |
| RLS on dAh/dSOC over partial windows with a fresh-cell OCV map | 23.29 mAh | 3.17 % | 58.71 mAh |
| No update (nominal 740 mAh) | 102.77 mAh | 14.01 % | |

The two anomalous checkpoints (cell 2 at 7400 cycles, cell 5 at 5000) are abrupt 1C-capacity
drops that the pseudo-OCV curve does not show; they are kept in the MAE. With them included, the largest ridge error is 86.27 mAh (11.73 % SOH). The RLS estimator is
biased because ageing shifts the electrode balance, so a fresh-cell OCV-SOC map assigns the wrong
SOC to a voltage.

End of life (80 % of each cell's initial capacity; the cells reach it at 4599-7993 cycles).
Mean absolute EOL error across the 8 cells:

| Prediction made at | linear, last 5 checkpoints | power law + population prior | prior only |
|---|---|---|---|
| 1000 cycles | 446 cycles | 814 cycles | 1060 cycles |
| 2000 cycles | 637 cycles | 813 cycles | 1060 cycles |
| 3000 cycles | 585 cycles | 643 cycles | 1060 cycles |
| 4000 cycles | 397 cycles | 546 cycles | 1060 cycles |

The fade in this data set is close to linear after the first few hundred cycles, so the
linear extrapolation beats the power-law model. Relative to the remaining life the errors grow
late in life (37.3 % at 4000 cycles for the linear method), and two cells' EOL is set by a
sudden drop that no smooth model predicts.

![SOH](results/soh/soh_overview.png)

### 4. BMS logic on a simulated 6S pack

States STANDBY, PRECHARGE, RUN, FAULT; faults OV (4.25 V), UV (2.50 V), OT (60 °C), discharge
and charge over-current, under-temperature charging, precharge timeout; each debounced by a
consecutive-sample counter and latched until a reset with the pack disabled and the condition
gone. Current limits derate with temperature and cell voltage. Passive balancing bleeds
cells more than 10 mV above the lowest cell (off below 3 mV), only at rest or on charge, through
33 Ω. The pack: 6 HG2-like 2RC cells with ±1.5 % capacity and ±5 % resistance spread, lumped
thermal model, precharge resistor and DC-link capacitor (all simulated).

| Scenario (100 ms task) | Result |
|---|---|
| start-up | precharge completes in 1.4 s |
| precharge resistor open | PRECHARGE_TIMEOUT fault 3.0 s after enable |
| charger ignores the limit, 4 A at full charge | OV fault 0.4 s after the first cell crosses 4.25 V, contactors open |
| 30 A for 0.2 s / for 0.6 s | short spike ignored; long spike faults 0.2 s after onset; reset returns to STANDBY |
| ambient ramp 25 to 85 °C | derating from 466.0 s, OT fault 0.9 s after a cell crosses 60 °C |

Balancing study (1 s task, 3 charge/2 h rest/discharge cycles, initial SOC spread 6.97 %): after
the third charge and rest the spread is 1.38 % with balancing vs 6.77 % without, and the pack
delivers 2.5248 Ah vs 2.3365 Ah per discharge (limited by the weakest cell).

![BMS](results/bms/bms_scenarios.png)

### 5. C99 port, back-to-back with Python

`c/src/batt_ekf.c` (2RC EKF) and `c/src/bms.c`: fixed-size, no dynamic memory, `-std=c99 -Wall
-Wextra -Wpedantic -Werror -ffp-contract=off`, gcc 13.3. Model tables are generated from the
identified model with 17 significant digits.

- **EKF**: 21 runs, 192319 steps (all 15 held-out cycles plus initial-error runs). Max |SOC
  difference| C vs Python: 4.4e-16; max RC-state difference 4.3e-16 V.
- **BMS**: 18210 samples from the five fault scenarios replayed through both: 0 state, fault,
  contactor or balancing mismatches; max current-limit difference 0.0 A.

CI repeats both comparisons on the committed inputs (1200 s LG snippet and all BMS vectors).

### 6. Simulink

`matlab/batt_ekf_sim.slx` is built from `matlab/build_model.m`: the 2RC ECM plant and the 2RC EKF
as MATLAB Function blocks, fixed-step discrete at 1 s, reading the same lookup tables. On the
1200 s snippet (with and without an initial error), UDDS 25 °C (15966 steps) and US06 25 °C the
Simulink SOC matches the Python EKF to within 1.1e-16 and the ECM voltage to within 1.8e-14 V
(`results/matlab/summary.json`). MathWorks products used: MATLAB and Simulink (R2026b). No code
generation was done for this project.

### 7. Physics-based comparison (PyBaMM)

SPM and SPMe with the published **Chen2020** parameters, which describe a different LG cell (M50,
21700, NMC811 / graphite-SiOx, 5 Ah) and are not fitted to the HG2. The HG2 current is scaled by
the capacity ratio (1.7997) so the C-rate matches; isothermal 25 °C. A third variant fits four
scalars of the SPMe (contact resistance, particle-diffusivity scales, electrolyte-transport scale)
on the Mixed1 training cycle. "Dynamic RMSE" compares only (equilibrium voltage - terminal
voltage), so the two cells' different OCV curves do not count against the physics models.

| Profile (25 °C) | 2RC ECM | SPM | SPMe | SPMe, 4 scalars fitted |
|---|---|---|---|---|
| HPPC level at 46 % SOC, RMSE / dynamic | 2.6 / 2.6 mV | 31.5 / 15.7 mV | 30.1 / 14.3 mV | 30.5 / 14.0 mV |
| UDDS (held out) | 11.8 / 11.8 mV | 38.8 / 29.6 mV | 46.9 / 46.3 mV | 45.0 / 30.5 mV |
| US06 (held out) | 22.9 / 22.9 mV | 40.5 / 44.8 mV | 102.0 / 117.7 mV * | 58.1 / 46.9 mV |

\* The published SPMe reaches the 2.0 V cut-off at 83 % of the US06 profile: at 6C-equivalent
pulses its electrolyte overpotential reaches 340.3 mV. The HG2 data shows no such collapse, and
the fit pushes electrolyte transport to its 100x bound, which suggests the HG2 (a high-power
cell) is much less electrolyte-limited than the M50 parameter set.

![PyBaMM US06](results/pybamm/pybamm_US06.png)

What the comparison says:
- For voltage prediction on this cell the fitted 2RC ECM has 1.8-4.5x lower RMSE on the two held-out cycles
  than a physics model borrowed from a different cell, even after fitting four scalars (1.8-12x when the HPPC
  window, which the ECM was identified on, is included).
- The ECM's own error grows at low SOC (UDDS dynamic RMSE 25.7 mV below 10 % SOC vs 7.8 mV above
  30 %), where the SPMe shows the negative-particle surface stoichiometry pulling away from the
  particle average (solid-diffusion limitation) - behaviour a fixed set of RC time constants does
  not represent. On UDDS the ECM error is larger where that gap exceeds 0.02 (17.5 vs 11.4 mV),
  but on US06 it is not (18.7 vs 28.4 mV), so this data does not pin the ECM's low-SOC error on
  solid diffusion alone.
- The electrochemical model has no temperature dependence in this comparison (the parameter set
  is for 25 °C), so it says nothing about the ECM's larger errors at 0 °C.

### 8. Reduced-order thermal model, coupled to the cell model

Heat is the resistive dissipation of the 2RC model (R0 and both RC branches, integrated exactly over
each step). A one-state lumped model (C dT/dt = q - (T - Ta)/R) is fitted on Mixed1 and Mixed2 and
then predicts the surface temperature of the **15 held-out drive cycles** open loop from the current,
the starting SOC and the first temperature sample, which also serves as the ambient (the chamber
temperature is not logged).

| Surface temperature, 15 held-out cycles | mean RMSE |
|---|---|
| start temperature held constant (baseline) | 0.818 °C |
| **one-state model** | **0.205 °C** |
| two-state (core and surface) model | 0.2 °C |
| one-state model, heat from the measured overpotential | 0.179 °C |

- The one-state model removes 74.9 % of the baseline error and is better on 15 of 15 cycles; its error
  is about twice the 0.105 °C step of the logged sensor. Worst cycle: 0.464 °C RMSE.
- It under-predicts the peak: mean peak-rise error -0.359 °C (mean absolute 0.379 °C), mostly at the
  end of discharge. That is the unsafe direction for a temperature limit; section 10 shows how the
  limiter handles it.
- Fitted values: C = 118.74 J/K (95 % interval ±7.4 %), R = 2.077 K/W (±11.2 %), time constant 246.6 s;
  t-intervals from 8 leave-one-run-out refits.
- **These are constants of the test rig, not of a bare 18650.** C is 2.64 times and R about 1/7 of the
  bare-cell values assumed in `batt/pack.py` (45 J/K, 15 K/W). Possible causes are clamps and leads that add
  heat capacity, forced airflow, and a sensor with poor contact that reads low; the data cannot separate them. It
  does prefer the fitted values: with C fixed at 45 J/K and R refitted (1.952 K/W) the held-out RMSE is 0.287 °C, and
  with both `pack.py` values 3.997 °C. The temperatures in section 10 therefore apply to a cell in that rig; a
  bare cell heats faster, and section 10 includes that case.
- **One state is used, from the training data and identifiability.** The second state lowers the training RMSE
  from 0.208 to 0.205 °C, far below the sensor step, and surface data cannot fix the split: the heat-to-surface
  response has three coefficients for four parameters, so core-to-surface resistances from 0.76 to 7.01 K/W give
  the same surface temperature to 1e-12 °C. The held-out gain, 0.005 °C, agrees. No core temperature is reported.
- Entropic heat is left out: the dOCV/dT implied by the per-temperature OCV tables changes sign
  between temperature pairs (mean -1.14 mV/K for 10-25 °C, +0.72 mV/K for 25-40 °C), so this data does
  not support a coefficient.

![Surface temperature on held-out cycles](results/thermal/temperature_held_out.png)

**Two-way coupling.** Temperature sets R0, R, τ and OCV; the circuit's dissipation heats the cell.
Held-out terminal-voltage RMSE (mean of 15 cycles):

| Temperature given to the 2RC tables | mean RMSE | at 0 °C |
|---|---|---|
| start temperature, held constant (isothermal) | 20.57 mV | 33.36 mV |
| **predicted by the coupled model, no temperature sensor** | **19.08 mV** | **29.9 mV** |
| measured surface temperature (the 19.22 mV of section 1) | 19.22 mV | 30.35 mV |

The fair baseline for the coupled model is the isothermal 20.57 mV. The 19.22 mV of section 1 was
obtained with the *measured* temperature as an input; the coupled model reaches the same accuracy
without that sensor. The gain is concentrated where the cell heats up while cold (US06 at 0 °C: 69.6 to
55.54 mV); coupling is better on 9 of 15 cycles and changes the 25 and 40 °C means by less than 1 mV.

### 9. SOC estimation when the temperature is wrong

The same EKFs on the 15 held-out cycles with different temperature inputs (mean SOC RMSE, nominal
scenario, no retuning):

| Temperature input to the filter | EKF-2RC | EKF+bias-2RC |
|---|---|---|
| measured surface temperature | 1.42 % | 0.83 % |
| **thermal model, sensor lost after the first sample** | **1.35 %** | **0.82 %** |
| stuck at 0 °C | 5.88 % | 4.63 % |
| stuck at 10 °C | 3.87 % | 3.35 % |
| stuck at 25 °C | 3.22 % | 3.38 % |
| stuck at 40 °C | 4.7 % | 4.79 % |

A cell at 0 °C read as 40 °C gives 9.73 % RMSE (EKF-2RC, 2.6 % with the right temperature); a 40 °C cell
read as 0 °C gives 8.48 % (0.25 %). The cold side is the sensitive one: a 10 °C cell read as 0 °C (5.96 %)
is worse off than a 40 °C cell read as 25 °C (3.16 %). Giving the filter the correct capacity does not repair it (0 °C read as 40 °C: 10.26 %), so
the error comes from the resistance and OCV tables. Estimating a current bias does not absorb it either.

![SOC error against temperature input](results/thermal_soc/soc_vs_temperature_input.png)

### 10. Predictive current and power limits

`batt/limits.py` returns the largest constant current that can be held for 2, 10 or 30 s from the present
state without leaving the envelope: 2.8-4.2 V, 5-100 % SOC, 55 °C less a margin, a charge-rate curve from
an electrochemical model (section 11), and a current rating derated from 50 °C upwards and below
10 °C for charging. It bisects on the coupled model, so heating and SOC change during the pulse count.
Ageing enters as less capacity and more resistance.

![Closed loop with and without the limiter](results/limits/closed_loop.gif)

*Simulated: 85 % SOH cell at 40 °C ambient, 18 A for 40 s in every minute, 1500 s in total. Without the limiter the cell
reaches 59.02 °C and trips the BMS under-voltage fault at 562.1 s after 5.52 Wh; with it the cell stays at
or below 52.4 °C, never trips, and delivers 6.28 Wh. Thermal constants of the test rig (section 8).*

**Against measured pulses.** The LG HPPC test applies about 10 s pulses and cuts or current-limits them
at 2.8 V and 4.2 V, which gives a measured yes/no answer for a 10 s limit. HPPC pulses are **not held
out**: they were used in stage 1 of the identification.

| HPPC pulses (not held out) | discharge | charge |
|---|---|---|
| completed pulses the predicted limit allows | 157 of 158 | 140 of 140 |
| voltage-limited pulses it refuses | 14 of 18 | 22 of 22 |
| end-of-pulse voltage RMSE | 37.6 mV | 13.2 mV |
| current error at the measured end voltage, median / 95th percentile | 5.6 / 17.8 % | 6.6 / 16.2 % |

Together: 297 of 298 completed HPPC pulses allowed and 36 of 40 voltage-limited ones refused (not held
out). The 4 that the limit wrongly allowed are all discharges at 3-12 % SOC. The tester cut them at 2.8 V
after 6.1-9.2 s, and the predicted 10 s limit was 7-23 % above the applied current. The likely
reasons: OCV and resistance change fastest there, HPPC levels are sparse, and a 2RC model has no term for
the diffusion limit that ends such a pulse. Low-SOC discharge limits therefore need a current margin of that size. The
largest voltage errors are at 0 °C (65.5 mV RMSE, 241.0 mV worst, near full charge, where the model predicts
too low a voltage and the limit is conservative).

**Held-out drive cycles.** From the EKF state, terminal voltage 2, 10 and 30 s ahead is predicted with
12.19, 12.58 and 13.93 mV mean RMSE (15 held-out cycles, future current known).

**Check on the simulated plant** (same equations, 0.1 s step; 5670 limits, 4779 of them above 0 A, over 15 SOC from 0 to 97 %,
7 temperatures, 3 ages, 3 load histories):

| | result |
|---|---|
| largest voltage excess when holding the limit | 1.362 mV; no SOC, temperature or charge-rate violation |
| limits set by a prediction (the rest are the current rating) | 3213; all 3213 violate a constraint 2 % above (2457 of 2457 for the limits above 0 A) |
| brute-force current scan with separately written constraint checks | 1296 of 1296 limits agree within one scan step (1/200 of the rating) |
| one-shot formula with frozen parameters instead of bisection | 386 of 4779 exceed the voltage limit by more than 1 mV, up to 82.4 mV |
| fresh-cell limits applied to aged cells | 682 of 3186 exceed it by more than 1 mV, up to 856.5 mV |

**Temperature margin.** The thermal model reads low by at most 0.852 °C on the *training* cycles, so
the limiter subtracts 0.9 °C from 55 °C; on the held-out cycles the largest shortfall is 0.779 °C. As a
harder test, the plant is made to heat up faster than the limiter's model expects:

| Plant | over-temperature trip without limiter | peak with limiter | single 300 s limit ends above 55 °C by up to |
|---|---|---|---|
| 1.326 times the heating (worst peak-rise ratio on training cycles) | 328.3 s | 52.83 °C | 3.7 °C |
| 2.031 times (worst held-out ratio, UDDS at 40 °C) | 198.8 s | 53.16 °C | 13.6 °C |
| bare-cell constants of `batt/pack.py` | 121.8 s | 54.01 °C | 37.7 °C |

- **In closed loop the limiter keeps all three plants below 55 °C.** The result is the same with no margin: the
  measured temperature is fed back every second and the rating is derated from 50 °C, and that is what
  protects the cell.
- **The margin does not cover a long open-loop hold** on a plant that heats faster than the model. Such a
  limit has to be recomputed as the measured temperature moves; applied once, it is not safe on these plants.
- 8 of 15 held-out cycles exceed the training ratio of 1.326. Those are cycles with small measured rises
  (0.63-2.31 °C), where a few tenths of a degree make a large ratio. The margin was not changed after seeing
  them, so the held-out cycles remain a check.
- Within 30 s the temperature prediction never sets the limit, because the thermal time constant is
  246.6 s. For a 300 s hold it sets 16 of 24 limits, which end at 54.1 °C (55 °C less the margin) to within 3.2 mK.

**Ageing.** 517 Oxford checkpoints give R/R_fresh = 1 + 3.62 (1 - SOH) for the 1C apparent resistance
(leave-one-cell-out error 0.086). Those are 740 mAh pouch cells of another chemistry aged at 40 °C, so
the trend is an assumption for the HG2. Growth accelerates beyond 20 % fade, where the line is low by 0.112
on average.

![Power limits, measured pulses and resistance growth](results/limits/limits_overview.png)

### 11. Charge limit from the anode potential

Lithium plating becomes possible when the negative electrode falls below 0 V against lithium. A
Doyle-Fuller-Newman model (PyBaMM, **Chen2020 parameters: the LG M50, a different cell from the
HG2**, isothermal 25 °C) gives the charge rate at which that happens at each SOC.

- Constant-current charging reaches 0 V at 54.6 % SOC at 1C and at 26.0 % SOC at 1.5C; at 0.4C it stays above.
- Reading the limit off those runs is not safe: a charge that follows it reaches -26.9 mV, because the
  electrode arrives more polarised. The curve is lowered iteratively until charges started at 0, 20, 40 and
  60 % SOC keep 5 mV in hand. Checked afterwards with a start at 80 % SOC, a 2 s current profile and a doubled
  mesh, the lowest potential is 4.6 mV.
- Following the curve takes 45.2 min from 0 to 80 %. Constant 1C takes 48 min and reaches -40.5 mV.
- These runs end at a set SOC, with the upper voltage cut-off raised from 4.2 to 4.6 V to follow the potential
  further. At the stock 4.2 V, constant 1C ends at 68.0 % SOC with a minimum of -18.7 mV. A charge that follows the
  curve from empty reaches 4.2 V at 79.5 % SOC; beyond that the voltage limit has to take over on this cell.
- SOC and C-rate refer to the 5.1532 Ah the parameter set holds between its voltage limits, not the nominal 5 Ah.
- Doubling or tripling the mesh moves the potential by at most 0.33 mV and the 1C crossing by 0.0002 SOC.
  SPMe differs from DFN by up to 44.22 mV and puts the 1C crossing at 61.1 % SOC, so DFN is used.

The curve is part of the limiter. On the HG2 model at 25 °C it sets the 10 s charge limit from 9 % SOC
upwards on a fresh cell; below that the 6 A rating does, and the voltage limit only takes over at 99 %
SOC on an aged cell. At 50 % SOC it cuts the limit from 6 A to 2.66 A.

![Which constraint sets the charge limit](results/limits/charge_limit_constraints.png)

It is a limit *shape* transferred by C-rate, not an HG2 plating limit. The parameter set carries no
temperature dependence, so the curve says nothing about cold charging; the 0-10 °C ramp to zero is a
separate rule.

### 12. Real-time artefacts: C99 and FMU

- **C99**: `batt_thermal.c` (coupled cell) and `batt_limits.c` (limiter), same rules as section 5. Against
  Python the difference is 0.0 on 259440 plant steps (15 held-out cycles, fresh and aged) and on 4176
  limits (0-97 % SOC, 70-100 % SOH, 15 of them set by the temperature limit), with 0 binding-constraint
  mismatches. One plant step takes 71.7 ns and one limit 11.19 us on average on the host PC (not a microcontroller figure).
- **FMU**: `scripts/build_fmu.py` packs the same C code as an FMI 2.0 co-simulation unit (Linux x86-64) with
  current and ambient temperature as inputs and voltage, SOC, temperature and heat as outputs. FMPy
  reports 0 problems; over 34130 steps (1200 s snippet at 0.1, 1 and 10 s communication steps, US06 at four
  temperatures, fresh and aged) all outputs equal the Python reference (difference 0.0).
- Two tools from the FMI project load the same FMU independently: the FMU Compliance Checker 2.0.4
  (0 warnings, 0 errors) and fmusim 0.18.0; both reproduce the Python outputs at all 1199 points.

## Design decisions and trade-offs

- **Identification on HPPC, refinement on separate training cycles, validation on cycles never
  used for fitting.** The HPPC-only numbers are reported too, because the gap between them is the
  main modelling finding.
- **Lookup tables, not analytic fits**, for OCV and R/τ: easier to port to C and to a BMS; the
  5-term analytic OCV model leaves 13.41 mV RMSE against the measured curve at 25 °C.
- **1 Hz bin-averaged data** for all drive-cycle work, matching a typical BMS SOC task; R0 is
  therefore a 1 s resistance.
- **Filter noise from training residuals**, not tuned on the test cycles.
- **Python is the reference; C and Simulink are checked against it to machine precision**, so the
  C port and the model can be trusted to compute the same thing, on the host PC.
- **One thermal state, not two**: the second state lowers the training RMSE by 0.003 °C and cannot be identified
  from surface data.
- **Limits by bisection on the full model**, because the one-shot formula with frozen parameters exceeds
  the voltage limit in 386 of 4779 cases; the bisection has a fixed upper bound on its work.
- **Leave-one-cell-out** for every SOH model, including the population prior for EOL.

## Scope and limitations

- Offline analysis of other people's published lab data, plus simulation. No cell, pack, BMS board
  or vehicle was tested for this project; the C code was compiled and run on a PC, not on a microcontroller.
- One HG2 cell per temperature; parameters are not checked against cell-to-cell variation or ageing.
- The SOC reference is the tester's Coulomb count, so it shares any error in the capacity
  normalisation; the filters are given the same capacity unless the scenario says otherwise.
- The ECM has no hysteresis state and no current-dependent resistance; it is weakest below 10 % SOC, at
  high C-rate and at 0 °C. Its stage-2 tables were fitted at the nominal chamber temperature, so they
  already contain some self-heating of the training cycles.
- Thermal model: compared with one surface sensor on one cell per temperature, rises up to 4.52 °C and
  temperatures up to 40.8 °C. The limit and closed-loop results above about 41 °C are extrapolation, with
  resistances held at their 40 °C values. Core temperature is not observable in this data. The
  effective C and R belong to that test rig, and so do the closed-loop and 300 s temperatures; a bare cell
  heats faster and a pack has other cooling.
- Limits: compared with measured HPPC pulses (not held out) for a fresh cell. The grid, the ageing cases,
  the temperature limit and the closed loop are simulation with the limiter's own model equations.
  The envelope values are illustrative, not from a cell datasheet.
- The resistance-growth trend (Oxford cells) and the charge-rate curve (LG M50 parameters) come from
  other cells and are not checked on the HG2.
- The ECM refinement weight (ridge penalty) was set once after a first run under-fitted the
  training cycles; there was no separate validation split for that choice.
- SOH uses 8 cells of one chemistry ageing under one condition at 40 °C, too few for general claims; features come from a slow
  pseudo-OCV charge that a vehicle would rarely see in full.
- The BMS pack with its own per-cell thermal constants, precharge circuit and fault injections are simulated; thresholds are
  illustrative, not from a cell datasheet; no ISO 26262 / functional-safety analysis.
- The PyBaMM comparison uses another cell's parameters; it is a qualitative comparison of model
  structure, not a parameterised electrochemical model of the HG2.

## Next steps

- Refit the thermal model on data with a logged chamber temperature, larger temperature rises and a
  core or second surface sensor, so that heating above 41 °C and a core state can be tested.
- Add a low-SOC diffusion term, or an SOC-dependent current margin, for the discharge limits below 12 % SOC.
- Add a one-state hysteresis model and current-dependent R0, and identify them on the same split.
- Joint SOC + capacity estimation (dual EKF) using the Oxford-style partial-charge features online.
- Fixed-point or single-precision C variant with a cycle count on an MCU simulator.
- Parameterise the SPMe for the HG2 from its own OCV and pulse data, then use it as a "virtual
  truth" for the filters at temperatures the dataset does not cover, and to replace the borrowed charge-rate curve.

## Docs

- [Design notes](docs/DESIGN_NOTES.md): pipeline, model and filter equations, design choices, and which script writes each result file.

## Licence

Code: MIT (see `LICENSE`). Derivatives of the LG HG2 data: CC BY 4.0, namely `data/derived/`, the OCV and
parameter tables and other files in `results/ecm/`, the tables generated from them (`c/include/cell_tables.h`),
the identified constants and per-cycle tables in `results/thermal/`, and `results/limits/measured_pulses.csv` and
`horizon_prediction.csv`. Derivatives of the Oxford data: ODbL 1.0 (`results/soh/` tables). Sources as described above.
