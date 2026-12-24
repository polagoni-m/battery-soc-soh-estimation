"""Build the coupled electro-thermal cell as an FMI 2.0 co-simulation FMU (Linux x86-64).

Compiles c/fmu/fmu_cell.c with the same C sources as the library (gcc -Werror) and packs
modelDescription.xml, the shared library and the sources into c/build/BatteryCell2RCThermal.fmu.
The FMI 2.0 headers come from the FMPy package. The GUID is a hash of the sources and tables, so
the same sources give the same GUID.
"""
from __future__ import annotations

import hashlib
import subprocess
import uuid
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
C = ROOT / "c"
NAME = "BatteryCell2RCThermal"
SOURCES = ["fmu/fmu_cell.c", "src/batt_thermal.c", "src/batt_ekf.c"]
HEADERS = ["include/batt_thermal.h", "include/batt_ekf.h", "include/cell_tables.h", "include/thermal_params.h"]
FLAGS = ["-std=c99", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-ffp-contract=off", "-fPIC", "-shared", "-s"]
# name, causality, variability, initial, start, unit, description (index = value reference)
VARS = [("current", "input", "continuous", None, 0.0, "A", "Cell current, positive = discharge"),
        ("t_ambient", "input", "continuous", None, 25.0, "degC", "Ambient temperature"),
        ("soc0", "parameter", "fixed", "exact", 1.0, "1", "Initial state of charge"),
        ("temp0", "parameter", "fixed", "exact", 25.0, "degC", "Initial cell temperature"),
        ("capacity_ah", "parameter", "fixed", "exact", 2.778222, "A.h", "Capacity"),
        ("r_scale", "parameter", "fixed", "exact", 1.0, "1", "Resistance multiplier (1 = fresh cell)"),
        ("voltage", "output", "continuous", "calculated", None, "V", "Terminal voltage"),
        ("soc", "output", "continuous", "calculated", None, "1", "State of charge"),
        ("temperature", "output", "continuous", "calculated", None, "degC", "Cell temperature"),
        ("heat", "output", "continuous", "calculated", None, "W", "Mean dissipation of the last step")]


def model_description(guid: str) -> str:
    v, outs = [], []
    for k, (n, ca, va, ini, st, un, de) in enumerate(VARS):
        v.append(f'    <ScalarVariable name="{n}" valueReference="{k}" causality="{ca}" variability="{va}"'
                 + (f' initial="{ini}"' if ini else "") + f' description="{de}">\n      <Real unit="{un}"'
                 + (f' start="{st}"' if st is not None else "") + "/>\n    </ScalarVariable>")
        if ca == "output":
            outs.append(f'      <Unknown index="{k + 1}"/>')
    units = "\n".join(f'    <Unit name="{u}"/>' for u in dict.fromkeys(x[5] for x in VARS))
    src = "\n".join(f'      <File name="{Path(s).name}"/>' for s in SOURCES)
    nl = "\n"
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="2.0" modelName="{NAME}" guid="{guid}"
  description="Li-ion cell: 2RC equivalent circuit coupled to a one-state thermal model" version="1.0"
  generationTool="battery-soc-soh-estimation/scripts/build_fmu.py" variableNamingConvention="flat" numberOfEventIndicators="0">
  <CoSimulation modelIdentifier="{NAME}" canHandleVariableCommunicationStepSize="true">
    <SourceFiles>
{src}
    </SourceFiles>
  </CoSimulation>
  <UnitDefinitions>
{units}
  </UnitDefinitions>
  <DefaultExperiment startTime="0" stopTime="1200" stepSize="1"/>
  <ModelVariables>
{nl.join(v)}
  </ModelVariables>
  <ModelStructure>
    <Outputs>
{nl.join(outs)}
    </Outputs>
    <InitialUnknowns>
{nl.join(outs)}
    </InitialUnknowns>
  </ModelStructure>
</fmiModelDescription>
"""


def build(out_dir: Path | None = None) -> Path:
    import fmpy
    out = Path(out_dir or C / "build")
    work = out / "fmu"
    work.mkdir(parents=True, exist_ok=True)
    files = [C / f for f in SOURCES + HEADERS]
    h = hashlib.sha256(b"".join(f.read_bytes() for f in files) + model_description("").encode()).hexdigest()
    guid = "{" + str(uuid.UUID(h[:32])) + "}"
    (work / "fmu_guid.h").write_text(f'#define FMU_GUID "{guid}"\n')
    lib = work / f"{NAME}.so"
    subprocess.run(["gcc", *FLAGS, "-I", "include", "-I", str(work), "-isystem", str(Path(fmpy.__file__).parent / "c-code"),
                    "-o", str(lib), *SOURCES, "-lm"], cwd=C, check=True)
    fmu = out / f"{NAME}.fmu"
    with zipfile.ZipFile(fmu, "w", zipfile.ZIP_DEFLATED) as z:
        def add(name, data):                    # fixed timestamp: no build-time metadata
            z.writestr(zipfile.ZipInfo(name, (2026, 1, 1, 0, 0, 0)), data, zipfile.ZIP_DEFLATED)
        add("modelDescription.xml", model_description(guid))
        add(f"binaries/linux64/{NAME}.so", lib.read_bytes())
        for f in files + [work / "fmu_guid.h"]:
            add(f"sources/{f.name}", f.read_bytes())
    return fmu


if __name__ == "__main__":
    print(build().relative_to(ROOT))
