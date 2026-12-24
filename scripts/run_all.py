"""Reproduce every committed result (needs the raw data: python scripts/fetch_data.py).

Order matters: the ECM tables feed the thermal model, the SOC filters, the BMS pack model, the C
tables and the PyBaMM / Simulink comparisons; the limits use the thermal and plating results. The Simulink step needs MATLAB and is run separately
(see README).
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEPS = [["scripts/run_ecm.py"], ["scripts/run_thermal.py"], ["scripts/run_plating.py"],
         ["scripts/gen_c_tables.py"], ["scripts/run_soc.py"], ["scripts/run_thermal_soc.py"],
         ["scripts/run_soh.py"], ["scripts/run_bms.py"], ["scripts/run_limits.py"],
         ["scripts/run_c_b2b.py", "--full"], ["scripts/run_c_b2b.py"], ["scripts/run_c_thermal_b2b.py", "--full"],
         ["scripts/run_fmu.py", "--full"], ["scripts/run_pybamm.py"],
         ["scripts/export_matlab_refs.py"]]

for step in STEPS:
    print(">>", " ".join(step), flush=True)
    subprocess.run([sys.executable, *step], cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
print("done")
