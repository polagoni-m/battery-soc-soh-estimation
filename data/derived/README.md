# Derived data (small, committed for CI)

Both files are derived from the **LG 18650HG2 Li-ion Battery Data** by P. Kollmeyer, C. Vidal,
M. Naguib and M. Skells (McMaster University), Mendeley Data, doi:10.17632/cp3473x7xv.3,
licensed **CC BY 4.0** (https://creativecommons.org/licenses/by/4.0/). Changes made:

- `lg_hg2_ocv.csv`: OCV-SOC table at 0/10/25/40 °C, computed by `scripts/run_ecm.py` from the
  C/20 discharge and charge tests (branch average, shifted through the HPPC 1 h rest voltages).
- `lg_hg2_us06_25C_1hz_head.csv`: the first 1200 s of the 25 °C US06 test, bin-averaged to 1 Hz,
  current sign flipped (discharge positive).

The original data is not redistributed here; `scripts/fetch_data.py` downloads it.
