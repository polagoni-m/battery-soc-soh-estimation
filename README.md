# battery-soc-soh-estimation

[![ci](https://github.com/polagoni-m/battery-soc-soh-estimation/actions/workflows/ci.yml/badge.svg)](https://github.com/polagoni-m/battery-soc-soh-estimation/actions/workflows/ci.yml)

Li-ion cell modelling, SOC and SOH estimation, and BMS logic, built and evaluated offline on
public lab data: 1RC/2RC equivalent-circuit models identified on LG 18650HG2 HPPC tests and
validated on held-out drive cycles at 0-40 °C; Coulomb counting, EKF, UKF and a bias-augmented
EKF under sensor faults; capacity-fade estimation and end-of-life prediction on the Oxford
degradation data with a leave-one-cell-out split; a BMS state machine on a simulated 6-series
pack; a portable C99 port of the EKF and BMS checked back-to-back against Python; a Simulink
model checked against Python; and a PyBaMM single-particle-model comparison.

Headline results: **19.22 mV** mean voltage RMSE on 15 held-out drive cycles at 0-40 °C (2RC refined);
**0.83 %** SOC RMSE for the bias-augmented EKF under a +100 mA sensor bias (Coulomb counting 5.16 %);
**0.42 %** SOH MAE leave-one-cell-out; the C99 EKF matches Python to 4.4e-16 in SOC.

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
  OX --> SOH[SOH: ICA/partial-charge<br/>features, ridge, RLS]
  OX --> RUL[EOL / RUL prediction<br/>leave-one-cell-out]
```

| Folder | Contents |
|---|---|
| `batt/` | Python reference: `data`, `ocv`, `ecm`, `estimators`, `soh`, `bms`, `pack` |
| `scripts/` | `fetch_data.py`, one `run_*.py` per study, `run_all.py`, `gen_c_tables.py`, `export_matlab_refs.py` |
| `c/` | C99 EKF (`batt_ekf.c`) and BMS (`bms.c`), generated tables, replay tools, C unit tests, Makefile |
| `matlab/` | Simulink model `batt_ekf_sim.slx`, the script that builds it, MATLAB EKF/ECM functions, comparison runner |
| `results/` | Every number and plot quoted below (JSON/CSV/PNG) |
| `tests/` | pytest suite (synthetic-truth tests + checks of committed results and of this README) |

## Data

| Dataset | Used for | Licence | Committed? |
|---|---|---|---|
| **LG 18650HG2 Li-ion Battery Data**, P. Kollmeyer, C. Vidal, M. Naguib, M. Skells, McMaster University, Mendeley Data, [doi:10.17632/cp3473x7xv.3](https://doi.org/10.17632/cp3473x7xv.3). 3 Ah cell; C/20, HPPC, UDDS/HWFET/LA92/US06/Mixed cycles at 0, 10, 25, 40 °C. | OCV, ECM identification and validation, SOC filters | CC BY 4.0 | No (32 files, 48 MB fetched with SHA-256 check). Two small derivatives in `data/derived/` (see its README for the changes made). |
| **Oxford Battery Degradation Dataset 1**, C. Birkl, D. Howey, University of Oxford, [doi:10.5287/bodleian:KO2kdmYGg](https://doi.org/10.5287/bodleian:KO2kdmYGg); see also C. R. Birkl, *Diagnosis and Prognosis of Degradation in Lithium-Ion Batteries*, PhD thesis, Oxford, 2017. 8 Kokam 740 mAh pouch cells, Artemis urban drive-cycle ageing at 40 °C, 1C and pseudo-OCV characterisation every 100 cycles. | SOH and end-of-life | ODbL 1.0 (contents DbCL 1.0) | No. Extracted per-checkpoint tables in `results/soh/` are shared under ODbL 1.0 (`results/soh/DATA-LICENCE.md`). |
| **PyBaMM "Chen2020" parameter set**: C.-H. Chen et al., *J. Electrochem. Soc.* 167, 080534 (2020), LG M50 21700 cell. | Physics-model comparison | PyBaMM is BSD-3-Clause | Used through the `pybamm` package. |

The reference SOC is the tester's own Coulomb count (0.1 % of full-scale current accuracy),
normalised by the C/20 capacity at each temperature (2.5961 Ah at 0 °C, 2.7782 Ah at 25 °C).

## How to run

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
make -C c all test                 # C99 build with gcc -Werror, C unit tests
python -m pytest -q                # no raw data needed

python scripts/fetch_data.py       # ~48 MB LG files + 266 MB Oxford file into ~/data/battery
python scripts/run_all.py          # regenerates everything in results/ except the Simulink file
```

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
30 % initial error the EKF-2RC entered and stayed within ±2 % after a median 102 s. Python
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
drops that the pseudo-OCV curve does not show; they are kept in the MAE. The RLS estimator is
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
- For voltage prediction on this cell the fitted 2RC ECM has 1.8-12x lower RMSE than a physics
  model borrowed from a different cell, even after fitting four scalars.
- The ECM's own error grows at low SOC (UDDS dynamic RMSE 25.7 mV below 10 % SOC vs 7.8 mV above
  30 %), where the SPMe shows the negative-particle surface stoichiometry pulling away from the
  particle average (solid-diffusion limitation) - behaviour a fixed set of RC time constants does
  not represent. On UDDS the ECM error is larger where that gap exceeds 0.02 (17.5 vs 11.4 mV),
  but on US06 it is not (18.7 vs 28.4 mV), so this data does not pin the ECM's low-SOC error on
  solid diffusion alone.
- The electrochemical model has no temperature dependence in this comparison (the parameter set
  is for 25 °C), so it says nothing about the ECM's larger errors at 0 °C.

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
- **Leave-one-cell-out** for every SOH model, including the population prior for EOL.

## Scope and limitations

- Offline analysis of other people's published lab data, plus simulation. No cell, pack, BMS board
  or vehicle was tested for this project; the C code was compiled and run on a PC, not on a microcontroller.
- One HG2 cell per temperature; parameters are not checked against cell-to-cell variation or ageing.
- The SOC reference is the tester's Coulomb count, so it shares any error in the capacity
  normalisation; the filters are given the same capacity unless the scenario says otherwise.
- The ECM has no hysteresis state, no current-dependent resistance and no thermal coupling; it is
  weakest below 10 % SOC, at high C-rate and at 0 °C.
- The ECM refinement weight (ridge penalty) was set once after a first run under-fitted the
  training cycles; there was no separate validation split for that choice.
- SOH uses 8 cells of one chemistry ageing under one condition at 40 °C, too few for general claims; features come from a slow
  pseudo-OCV charge that a vehicle would rarely see in full.
- The BMS pack, thermal model, precharge circuit and fault injections are simulated; thresholds are
  illustrative, not from a cell datasheet; no ISO 26262 / functional-safety analysis.
- The PyBaMM comparison uses another cell's parameters; it is a qualitative comparison of model
  structure, not a parameterised electrochemical model of the HG2.

## Next steps

- Add a one-state hysteresis model and current-dependent R0, and identify them on the same split.
- Joint SOC + capacity estimation (dual EKF) using the Oxford-style partial-charge features online.
- Fixed-point or single-precision C variant with a cycle count on an MCU simulator.
- Parameterise the SPMe for the HG2 from its own OCV and pulse data, then use it as a "virtual
  truth" for the filters at temperatures the dataset does not cover.

## Docs

- [Design notes](docs/DESIGN_NOTES.md): pipeline, model and filter equations, design choices, and which script writes each result file.

## Licence

Code: MIT (see `LICENSE`). Data derivatives: CC BY 4.0 (`data/derived/`) and ODbL 1.0
(`results/soh/` tables), as described above.
