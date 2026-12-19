"""Battery-management logic: contactor/precharge state machine, debounced faults, current
derating and passive cell balancing. Reference implementation of c/src/bms.c (same
arithmetic, same integer debounce counters) so the two can be compared sample by sample.

Sign convention: current > 0 = discharge.
"""
from __future__ import annotations

from dataclasses import dataclass, field

# states
STANDBY, PRECHARGE, RUN, FAULT = 0, 1, 2, 3
STATE_NAMES = {STANDBY: "STANDBY", PRECHARGE: "PRECHARGE", RUN: "RUN", FAULT: "FAULT"}
# fault bits
F_OV, F_UV, F_OT, F_OC_DIS, F_OC_CHG, F_PRECHARGE, F_UT_CHG = 1, 2, 4, 8, 16, 32, 64
FAULT_NAMES = {F_OV: "OV", F_UV: "UV", F_OT: "OT", F_OC_DIS: "OC_DIS", F_OC_CHG: "OC_CHG",
               F_PRECHARGE: "PRECHARGE_TIMEOUT", F_UT_CHG: "UT_CHG"}


@dataclass
class BmsConfig:
    dt: float = 0.1                 # task period [s]
    v_ov: float = 4.25              # cell over-voltage fault [V]
    v_uv: float = 2.50              # cell under-voltage fault [V]
    t_ot: float = 60.0              # over-temperature fault [degC]
    t_ut_chg: float = -5.0          # charging below this temperature is a fault [degC]
    i_oc_dis: float = 25.0          # discharge over-current fault [A]
    i_oc_chg: float = 8.0           # charge over-current fault [A]
    n_ov: int = 5                   # debounce counts (samples) per fault
    n_uv: int = 5
    n_ot: int = 10
    n_oc: int = 3
    n_ut: int = 10
    precharge_ratio: float = 0.95   # bus must reach this fraction of pack voltage
    precharge_timeout: float = 3.0  # [s]
    # derating (piecewise linear, 1 = full limit)
    i_max_dis: float = 20.0
    i_max_chg: float = 6.0
    t_derate_start: float = 45.0
    t_derate_end: float = 60.0
    t_chg_zero: float = 0.0
    t_chg_full: float = 10.0
    v_dis_derate_start: float = 3.20
    v_dis_derate_end: float = 2.80
    v_chg_derate_start: float = 4.10
    v_chg_derate_end: float = 4.20
    # passive balancing
    bal_v_min: float = 3.40         # only balance when the highest cell is above this
    bal_on_mv: float = 10.0         # start bleeding a cell this far above the lowest cell
    bal_off_mv: float = 3.0         # stop when within this
    bal_i_max: float = 0.5          # only balance when |I| below this or charging


@dataclass
class BmsInputs:
    v_cell: list
    t_cell: list
    current: float
    v_bus: float
    enable: bool
    fault_reset: bool = False


@dataclass
class BmsOutputs:
    state: int
    faults: int
    contactor_neg: bool
    contactor_pos: bool
    precharge_relay: bool
    i_lim_dis: float
    i_lim_chg: float
    balance: list


def _ramp(x, x_full, x_zero):
    """1 at x_full, 0 at x_zero, linear between, clamped (works for either direction)."""
    f = (x - x_zero) / (x_full - x_zero)
    return 0.0 if f < 0.0 else (1.0 if f > 1.0 else f)


@dataclass
class Bms:
    cfg: BmsConfig = field(default_factory=BmsConfig)
    n_cells: int = 6

    def __post_init__(self):
        self.state = STANDBY
        self.faults = 0
        self.cnt = {k: 0 for k in FAULT_NAMES}
        self.pre_timer = 0.0
        self.bal = [False] * self.n_cells

    def _debounce(self, bit, cond, n):
        if cond:
            self.cnt[bit] += 1
            if self.cnt[bit] >= n:
                self.faults |= bit
        else:
            self.cnt[bit] = 0

    def step(self, u: BmsInputs) -> BmsOutputs:
        c = self.cfg
        vmax, vmin = max(u.v_cell), min(u.v_cell)
        tmax, tmin = max(u.t_cell), min(u.t_cell)
        v_pack = sum(u.v_cell)
        # ---- fault detection (debounced, latched)
        self._debounce(F_OV, vmax > c.v_ov, c.n_ov)
        self._debounce(F_UV, vmin < c.v_uv, c.n_uv)
        self._debounce(F_OT, tmax > c.t_ot, c.n_ot)
        self._debounce(F_OC_DIS, u.current > c.i_oc_dis, c.n_oc)
        self._debounce(F_OC_CHG, -u.current > c.i_oc_chg, c.n_oc)
        self._debounce(F_UT_CHG, (tmin < c.t_ut_chg) and (u.current < -0.5), c.n_ut)

        # ---- state machine
        if self.faults and self.state != FAULT:
            self.state = FAULT
        if self.state == STANDBY:
            if u.enable and not self.faults:
                self.state = PRECHARGE
                self.pre_timer = 0.0
        elif self.state == PRECHARGE:
            self.pre_timer += c.dt
            if not u.enable:
                self.state = STANDBY
            elif u.v_bus >= c.precharge_ratio * v_pack:
                self.state = RUN
            elif self.pre_timer >= c.precharge_timeout:
                self.faults |= F_PRECHARGE
                self.state = FAULT
        elif self.state == RUN:
            if not u.enable:
                self.state = STANDBY
        elif self.state == FAULT:
            if u.fault_reset and not u.enable:
                # clear only the bits whose condition is gone (counters at zero)
                keep = 0
                for bit in (F_OV, F_UV, F_OT, F_OC_DIS, F_OC_CHG, F_UT_CHG):
                    if (self.faults & bit) and self.cnt[bit] > 0:
                        keep |= bit
                self.faults = keep
                if not self.faults:
                    self.state = STANDBY

        # ---- derating
        fT = _ramp(tmax, c.t_derate_start, c.t_derate_end)
        lim_dis = c.i_max_dis * fT * _ramp(vmin, c.v_dis_derate_start, c.v_dis_derate_end)
        lim_chg = (c.i_max_chg * fT * _ramp(tmin, c.t_chg_full, c.t_chg_zero)
                   * _ramp(vmax, c.v_chg_derate_start, c.v_chg_derate_end))
        if self.state != RUN:
            lim_dis = lim_chg = 0.0

        # ---- passive balancing (allowed at rest or while charging, never in FAULT)
        allow = (self.state != FAULT) and (vmax > c.bal_v_min) and (u.current < c.bal_i_max)
        for k in range(self.n_cells):
            d_mv = 1000.0 * (u.v_cell[k] - vmin)
            if not allow:
                self.bal[k] = False
            elif d_mv > c.bal_on_mv:
                self.bal[k] = True
            elif d_mv < c.bal_off_mv:
                self.bal[k] = False

        closed = self.state in (PRECHARGE, RUN)
        return BmsOutputs(self.state, self.faults, closed, self.state == RUN, self.state == PRECHARGE,
                          lim_dis, lim_chg, list(self.bal))
