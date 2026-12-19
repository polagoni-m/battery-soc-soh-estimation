"""Series pack simulator used to exercise the BMS logic (simulation only).

N series cells, each a 2RC Thevenin model from batt.ecm with its own capacity, resistance
scale and initial SOC; a lumped thermal model per cell; a DC bus capacitor charged through a
precharge resistor. Balancing bleed resistors discharge selected cells.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .ecm import EcmParams
from .ocv import OcvTable


@dataclass
class PackConfig:
    n: int = 6
    r_bleed: float = 33.0          # balancing resistor [ohm]
    r_pre: float = 50.0            # precharge resistor [ohm]
    c_bus: float = 10e-3           # DC-link capacitance [F]
    c_th: float = 45.0             # cell heat capacity [J/K] (18650, ~45 g)
    r_th: float = 15.0             # cell-to-ambient thermal resistance [K/W]


class Pack:
    def __init__(self, p: EcmParams, ocv: OcvTable, cfg: PackConfig, q_ah, r_scale, soc0, t_amb=25.0):
        self.p, self.ocv, self.cfg = p, ocv, cfg
        self.q = np.asarray(q_ah, float)
        self.rs = np.asarray(r_scale, float)
        self.soc = np.asarray(soc0, float).copy()
        self.vrc = np.zeros((p.n_rc, cfg.n))
        self.temp = np.full(cfg.n, float(t_amb))
        self.t_amb = float(t_amb)
        self.v_bus = 0.0
        self.v_cell = self.terminal(0.0, np.zeros(cfg.n))

    def terminal(self, i_pack, i_bleed):
        i = i_pack + i_bleed
        r0, _, _ = self.p.lookup(np.clip(self.soc, 0, 1), self.temp)
        ocv = np.array([self.ocv(s, t) for s, t in zip(self.soc, self.temp)])
        return ocv - self.rs * r0 * i - self.vrc.sum(0)

    def step(self, i_pack: float, balance, pre_relay: bool, main_closed: bool, dt: float):
        """Advance one step. Returns cell voltages after the step."""
        i_bleed = np.where(balance, self.v_cell / self.cfg.r_bleed, 0.0)
        i = i_pack + i_bleed
        s = np.clip(self.soc, 0, 1)
        r0, r, tau = self.p.lookup(s, self.temp)
        a = np.exp(-dt / tau)
        self.vrc = a * self.vrc + self.rs * r * (1 - a) * i
        self.soc = self.soc - dt * i / (3600.0 * self.q)
        heat = i ** 2 * self.rs * (r0 + r.sum(0))
        self.temp = self.temp + dt * (heat - (self.temp - self.t_amb) / self.cfg.r_th) / self.cfg.c_th
        self.v_cell = self.terminal(i_pack, i_bleed)
        v_pack = float(self.v_cell.sum())
        if main_closed:
            self.v_bus = v_pack
        elif pre_relay:
            self.v_bus += dt * (v_pack - self.v_bus) / (self.cfg.r_pre * self.cfg.c_bus)
        else:
            self.v_bus *= np.exp(-dt / 5.0)     # bleed-down of the open bus
        return self.v_cell
