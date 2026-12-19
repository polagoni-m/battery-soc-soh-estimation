"""Loaders for the two public datasets (raw files fetched by scripts/fetch_data.py).

Sign convention used everywhere in this package: current I > 0 means DISCHARGE
(the LG HG2 files log discharge as negative current; the loader flips it).
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np

LG_TEMPS = (0, 10, 25, 40)
LG_DRIVE_CYCLES = ("UDDS", "HWFET", "LA92", "US06", "Mixed1", "Mixed2")
LG_NOMINAL_AH = 3.0


def data_dir() -> Path:
    return Path(os.environ.get("BATT_DATA", Path.home() / "data" / "battery"))


@dataclass
class Series:
    """One test record. t [s], i [A, +discharge], v [V], ah [Ah, LG sign: discharge negative],
    temp [degC cell surface]."""
    name: str
    temp_amb: float
    t: np.ndarray
    i: np.ndarray
    v: np.ndarray
    ah: np.ndarray
    temp: np.ndarray

    def __len__(self) -> int:
        return len(self.t)


def _loadmat(path: Path) -> dict:
    from scipy.io import loadmat
    return loadmat(str(path), simplify_cells=True)


def load_lg(test: str, temp_c: int) -> Series:
    """Load one LG HG2 test (e.g. 'HPPC', 'C20DisCh', 'UDDS') at an ambient temperature.

    Rows with NaN in any channel (present in a few files) are dropped.
    """
    path = data_dir() / "lg_hg2" / f"{temp_c}degC" / f"{test}.mat"
    m = _loadmat(path)["meas"]
    t = np.asarray(m["Time"], float)
    i = -np.asarray(m["Current"], float)
    v = np.asarray(m["Voltage"], float)
    ah = np.asarray(m["Ah"], float)
    tc = np.asarray(m["Battery_Temp_degC"], float)
    ok = np.isfinite(t) & np.isfinite(i) & np.isfinite(v) & np.isfinite(ah) & np.isfinite(tc)
    t, i, v, ah, tc = t[ok], i[ok], v[ok], ah[ok], tc[ok]
    # keep strictly increasing time
    keep = np.concatenate([[True], np.diff(t) > 0])
    return Series(f"{test}_{temp_c}C", float(temp_c), t[keep] - t[keep][0], i[keep], v[keep], ah[keep],
                  tc[keep])


def lg_available() -> bool:
    return (data_dir() / "lg_hg2" / "25degC" / "HPPC.mat").exists()


def resample_1hz(s: Series, dt: float = 1.0) -> Series:
    """Bin-average a 10 Hz record onto a uniform grid (anti-aliasing for a 1 Hz BMS task).

    Current is the time-weighted mean over each bin (so the Ah throughput is preserved);
    voltage and temperature are bin means. Empty bins are linearly interpolated.
    """
    edges = np.arange(0.0, s.t[-1] + dt, dt)
    n = len(edges) - 1
    # integrate current with trapezoid-free ZOH: each sample's current holds until the next sample
    tt = np.append(s.t, s.t[-1])
    q = np.concatenate([[0.0], np.cumsum(s.i * np.diff(tt))])  # As at sample times (+end)
    tq = np.append(s.t, s.t[-1] + 1e-9)
    q_edges = np.interp(edges, tq, q)
    i_bin = np.diff(q_edges) / dt
    idx = np.clip(np.searchsorted(edges, s.t, side="right") - 1, 0, n - 1)
    cnt = np.bincount(idx, minlength=n)

    def bmean(x):
        sm = np.bincount(idx, weights=x, minlength=n)
        out = np.full(n, np.nan)
        out[cnt > 0] = sm[cnt > 0] / cnt[cnt > 0]
        good = np.flatnonzero(cnt > 0)
        return np.interp(np.arange(n), good, out[good])

    tc = edges[1:]
    ah = s.ah[0] - q_edges[1:] / 3600.0
    return Series(s.name, s.temp_amb, tc, i_bin, bmean(s.v), ah, bmean(s.temp))


# ----------------------------------------------------------------------------- Oxford
OX_NOMINAL_MAH = 740.0


def load_oxford() -> dict:
    """Return {cell_id: {cycle: {'C1dc': {...}, 'OCVch': {...}, ...}}} with numpy arrays."""
    m = _loadmat(data_dir() / "oxford" / "Oxford_Battery_Degradation_Dataset_1.mat")
    out = {}
    for c in sorted(k for k in m if k.startswith("Cell")):
        cells = {}
        for cyc, d in m[c].items():
            cells[int(cyc[3:])] = {k: {kk: np.asarray(vv, float) for kk, vv in d[k].items()} for k in d}
        out[int(c[4:])] = dict(sorted(cells.items()))
    return out


def oxford_available() -> bool:
    return (data_dir() / "oxford" / "Oxford_Battery_Degradation_Dataset_1.mat").exists()
