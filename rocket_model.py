"""
rocket_model.py - shared model for the SE-ROCKET 4.0 m sounding rocket
(tasks 12 & 13: CG variation during ascent, preliminary structural loads).

Everything here is a PRELIMINARY model. Every number marked  # ASSUMPTION
should be replaced with the team's own value (mass budget, OpenRocket Cd,
fin geometry, motor data) as soon as it is available.

Units: SI (m, kg, s, N, Pa) unless a name ends in _mm.
x-coordinates are measured from the nose tip, positive aft.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

G0 = 9.80665          # m/s^2
R_EARTH = 6_371_000.0  # m

# ---------------------------------------------------------------------------
# 1. Geometry (4.0 m baseline, stepped body as selected in Week 1-3, Case 2)
# ---------------------------------------------------------------------------
@dataclass
class Geometry:
    L_total: float = 4.000          # m, project spec
    # Von Karman nose cone
    L_nose: float = 0.500           # m (Week 1-3 / Week 7)
    d_nose_base: float = 0.130      # m
    # upper body tube 130 mm (payload, avionics, recovery)
    L_upper: float = 1.000          # m
    # conical transition 130 -> 180 mm
    L_trans: float = 0.200          # m
    # lower body tube 180 mm (motor bay)
    d_max: float = 0.180            # m, reference diameter (1 caliber)
    # motor bay 160 x 1950 mm, placed at the aft end of the lower tube
    motor_L: float = 1.950          # m
    motor_d: float = 0.160          # m
    motor_aft_gap: float = 0.020    # m, motor aft end to tail  # ASSUMPTION
    # fins: 4 x clipped delta (trapezoid)                      # ASSUMPTION
    n_fins: int = 4
    fin_root: float = 0.280         # m root chord
    fin_tip: float = 0.100          # m tip chord
    fin_span: float = 0.150         # m semi-span (exposed), sized in Task 12 for SM ~2 cal
    fin_sweep: float = 0.180        # m leading-edge sweep length (clipped delta: TE unswept)
    fin_t: float = 0.006            # m thickness
    fin_aft_gap: float = 0.000      # m, fin TE to tail

    @property
    def x_upper(self):      # start of upper tube
        return self.L_nose

    @property
    def x_trans(self):
        return self.L_nose + self.L_upper

    @property
    def x_lower(self):
        return self.x_trans + self.L_trans

    @property
    def L_lower(self):
        return self.L_total - self.x_lower

    @property
    def x_motor_aft(self):
        return self.L_total - self.motor_aft_gap

    @property
    def x_motor_fwd(self):
        return self.x_motor_aft - self.motor_L

    @property
    def x_fin_root_le(self):
        return self.L_total - self.fin_aft_gap - self.fin_root

    @property
    def A_ref(self):
        return math.pi * self.d_max ** 2 / 4

    @property
    def fin_area(self):     # one panel
        return 0.5 * (self.fin_root + self.fin_tip) * self.fin_span

    def fin_centroid_x(self):
        """x of one fin panel's area centroid (from nose tip)."""
        cr, ct, s, xs = self.fin_root, self.fin_tip, self.fin_span, self.fin_sweep
        # trapezoid with LE line from (0,0) to (xs,s); chord varies linearly
        # centroid chordwise = [cr^2 + cr*ct + ct^2 + xs*(cr + 2ct)] / [3(cr+ct)]
        xc = (cr**2 + cr * ct + ct**2 + xs * (cr + 2 * ct)) / (3 * (cr + ct))
        return self.x_fin_root_le + xc

    def check(self):
        msgs = []
        if self.x_motor_fwd < self.x_lower:
            msgs.append("Motor does not fit in the 180 mm lower tube.")
        if self.L_lower < self.motor_L + self.motor_aft_gap:
            msgs.append("Lower tube shorter than motor bay.")
        return msgs


# ---------------------------------------------------------------------------
# 2. Mass budget (bottom-up). mass kg, x_start/x_end m: mass is spread
#    uniformly over [x_start, x_end] (used for CG, inertia and load slicing).
# ---------------------------------------------------------------------------
@dataclass
class Item:
    name: str
    mass: float
    x0: float
    x1: float
    note: str = ""

    @property
    def xcg(self):
        return 0.5 * (self.x0 + self.x1)


RHO_GFRP = 1850.0   # kg/m^3 filament-wound E-glass/epoxy  # ASSUMPTION
RHO_AL7075 = 2810.0


def tube_mass(d_out, t, L, rho):
    return math.pi * (d_out - t) * t * L * rho


def build_mass_budget(geo: Geometry, airframe_scale: float = 1.0):
    """Return list of dry Items. airframe_scale multiplies structural masses
    (used for the 'heavier airframe' sensitivity study)."""
    g = geo
    t_up, t_low = 0.0025, 0.0030                              # ASSUMPTION
    s = airframe_scale
    fin_panel = g.fin_area * g.fin_t * RHO_GFRP
    items = [
        Item("Nose cone (GFRP, Von Karman)", 1.00 * s, 0.10, 0.50,
             "3 mm GFRP shell + tip + shoulder"),
        Item("Payload + avionics (TeleMega, Blue Raven, batteries, antenna)",
             1.33, 0.55, 0.80, "Week 1-3 payload 1.33 kg"),
        Item("Avionics bay structure (sled, bulkheads)", 1.00, 0.50, 0.90),
        Item("Recovery (drogue, main, harness, deployment)", 4.00, 0.90, 1.45,
             "sized in Task 13 recovery section"),
        Item("Upper body tube 130 mm (GFRP)",
             tube_mass(g.d_nose_base, t_up, g.L_upper, RHO_GFRP) * s,
             g.x_upper, g.x_trans),
        Item("Couplers + bulkheads", 1.50 * s, 1.40, 1.75),
        Item("Transition 130-180 mm (GFRP)", 0.60 * s, g.x_trans, g.x_lower),
        Item("Lower body tube 180 mm (GFRP)",
             tube_mass(g.d_max, t_low, g.L_lower, RHO_GFRP) * s,
             g.x_lower, g.L_total),
        Item("Fins x4 (G10, 6 mm)", g.n_fins * fin_panel * s,
             g.x_fin_root_le, g.L_total),
        Item("Fin can / attachment", 1.00 * s, g.x_fin_root_le, g.L_total),
        Item("Motor case (Al 7075, 3 mm) + closures",
             tube_mass(g.motor_d, 0.003, g.motor_L, RHO_AL7075) + 2.0,
             g.x_motor_fwd, g.x_motor_aft - 0.10),
        Item("Nozzle (graphite throat + phenolic)", 4.00,
             g.x_motor_aft - 0.25, g.x_motor_aft),
        Item("Wiring, fasteners, rail buttons, paint", 1.00, 0.5, 3.9),
    ]
    return items


@dataclass
class Motor:
    """Thrust curve + propellant. Propellant CG fixed at grain centre
    (core-burning grain burns radially), mass flow proportional to thrust."""
    name: str
    t: np.ndarray           # s
    F: np.ndarray           # N
    m_prop: float = 60.0    # kg
    Isp: float = 230.0      # s
    x0: float = 0.0         # grain fwd x
    x1: float = 0.0         # grain aft x

    def __post_init__(self):
        # cumulative impulse -> propellant consumed
        imp = np.concatenate([[0.0], np.cumsum(0.5 * (self.F[1:] + self.F[:-1]) * np.diff(self.t))])
        self.I_cum = imp
        self.I_total = imp[-1]

    @property
    def t_burn(self):
        return self.t[-1]

    def thrust(self, t):
        return float(np.interp(t, self.t, self.F, left=0.0, right=0.0))

    def prop_mass(self, t):
        I = np.interp(t, self.t, self.I_cum, left=0.0, right=self.I_total)
        return self.m_prop * (1.0 - I / self.I_total)

    @property
    def xcg(self):
        return 0.5 * (self.x0 + self.x1)

    def write_eng(self, path, dia_mm=160, len_mm=1950, m_total=None, maker="SE-ROCKET"):
        """RASP .eng file for OpenRocket (max 32 points recommended)."""
        m_total = m_total or self.m_prop + 16.0
        idx = np.linspace(0, len(self.t) - 1, min(len(self.t), 32)).astype(int)
        with open(path, "w") as f:
            f.write(f"; {self.name}  I_tot={self.I_total:.0f} Ns  Isp={self.Isp} s  (preliminary)\n")
            f.write(f"{self.name.replace(' ', '_')} {dia_mm} {len_mm} 0 "
                    f"{self.m_prop:.3f} {m_total:.3f} {maker}\n")
            for i in idx:
                if self.t[i] == 0:
                    continue
                f.write(f"   {self.t[i]:.3f} {self.F[i]:.1f}\n")
            f.write(";\n")


def make_motor(kind: str, geo: Geometry, I_total=60.0 * 230 * G0, **kw):
    """Thrust curves with the SAME total impulse (same 60 kg APCP, Isp 230 s).
    kinds: 'neutral', 'boost-sustain', 'long-burn'. Ramp-up 0.3 s, tail-off 0.8 s.
    """
    if kind == "neutral":
        F1 = kw.get("F", 6200.0)                  # N  -> T/W0 ~ 6.5
        segs = [(F1, None)]
    elif kind == "boost-sustain":
        F_b = kw.get("F_boost", 7600.0)            # N  -> T/W0 ~ 8
        t_b = kw.get("t_boost", 6.0)               # s  (best of sweep)
        F_s = kw.get("F_sustain", 2400.0)          # N  ~ drag at mid-burn
        segs = [(F_b, t_b), (F_s, None)]
    elif kind == "long-burn":
        F1 = kw.get("F", 4800.0)                   # N  -> T/W0 ~ 5
        segs = [(F1, None)]
    else:
        raise ValueError(kind)
    t_up, t_off = 0.3, 0.8
    # build piecewise-linear curve, then solve last segment duration for I_total
    pts_t, pts_F = [0.0], [0.0]
    tt = t_up
    pts_t.append(tt); pts_F.append(segs[0][0])
    I_used = 0.5 * segs[0][0] * t_up
    for i, (F, dur) in enumerate(segs):
        if dur is not None:
            tt += dur
            I_used += F * dur
            pts_t.append(tt); pts_F.append(F)
            nF = segs[i + 1][0]
            tt += 0.2; I_used += 0.5 * (F + nF) * 0.2
            pts_t.append(tt); pts_F.append(nF)
        else:
            rem = I_total - I_used - 0.5 * F * t_off
            dur_last = rem / F
            tt += dur_last
            pts_t.append(tt); pts_F.append(F)
            tt += t_off
            pts_t.append(tt); pts_F.append(0.0)
    t = np.array(pts_t)
    Fv = np.array(pts_F)
    # resample finely
    tf = np.linspace(0, t[-1], 400)
    Ff = np.interp(tf, t, Fv)
    grain_L = geo.motor_L - 0.15
    m = Motor(kind, tf, Ff, x0=geo.x_motor_fwd + 0.05, x1=geo.x_motor_fwd + 0.05 + grain_L)
    # tiny correction so impulse matches exactly
    m.F *= I_total / m.I_total
    m.__post_init__()
    return m


# ---------------------------------------------------------------------------
# 3. Atmosphere: US Standard Atmosphere 1976 (0-86 km) + exponential above
# ---------------------------------------------------------------------------
_H = [0, 11000, 20000, 32000, 47000, 51000, 71000, 84852]
_LAPSE = [-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002]
_R = 287.053
_GAMMA = 1.4


def _layers():
    T, P = [288.15], [101325.0]
    for i in range(len(_LAPSE)):
        h0, h1, L = _H[i], _H[i + 1], _LAPSE[i]
        T0, P0 = T[-1], P[-1]
        T1 = T0 + L * (h1 - h0)
        if L == 0:
            P1 = P0 * math.exp(-G0 * (h1 - h0) / (_R * T0))
        else:
            P1 = P0 * (T1 / T0) ** (-G0 / (L * _R))
        T.append(T1); P.append(P1)
    return T, P


_TB, _PB = _layers()


def atmosphere(z):
    """Geometric altitude z (m) -> (T K, p Pa, rho kg/m3, a m/s)."""
    z = max(z, 0.0)
    h = R_EARTH * z / (R_EARTH + z)  # geopotential
    if h >= _H[-1]:
        T = _TB[-1]
        p = _PB[-1] * math.exp(-G0 * (h - _H[-1]) / (_R * T))
    else:
        i = max(k for k in range(len(_LAPSE)) if _H[k] <= h)
        L, T0, P0 = _LAPSE[i], _TB[i], _PB[i]
        T = T0 + L * (h - _H[i])
        if L == 0:
            p = P0 * math.exp(-G0 * (h - _H[i]) / (_R * T0))
        else:
            p = P0 * (T / T0) ** (-G0 / (L * _R))
    rho = p / (_R * T)
    a = math.sqrt(_GAMMA * _R * T)
    return T, p, rho, a


# ---------------------------------------------------------------------------
# 4. Aerodynamics
# ---------------------------------------------------------------------------
# Zero-lift drag coefficient vs Mach, referenced to A_ref (180 mm).
# Typical finned slender sounding-rocket curve.        # ASSUMPTION
# Replace with OpenRocket export (Plot > Drag coefficient vs Mach) when ready.
CD_MACH = np.array([0.0, 0.5, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0])
CD_OFF = np.array([0.42, 0.40, 0.41, 0.45, 0.52, 0.62, 0.68, 0.68, 0.64, 0.55, 0.46, 0.40, 0.36, 0.31, 0.28, 0.26, 0.24])
CD_BASE_REDUCTION_ON = 0.08  # base drag partly removed by plume while burning  # ASSUMPTION


def cd(mach, burning=False):
    c = float(np.interp(mach, CD_MACH, CD_OFF))
    if burning:
        c -= CD_BASE_REDUCTION_ON * (1.0 if mach < 1.0 else max(0.3, 1.0 / mach))
    return c


@dataclass
class AeroComponent:
    name: str
    CNa: float
    xcp: float


def _fin_geometry(g: Geometry):
    cr, ct, s, xs = g.fin_root, g.fin_tip, g.fin_span, g.fin_sweep
    lm = math.sqrt(s**2 + (xs + 0.5 * ct - 0.5 * cr) ** 2)   # mid-chord line length
    AR = 2 * s**2 / (2 * g.fin_area)                          # panel pair aspect ratio
    cos_mc = s / lm                                           # cos(mid-chord sweep)
    return cr, ct, s, xs, lm, AR, cos_mc


def _fin_compressibility(g: Geometry, mach):
    """Ratio CNa_fin(M)/CNa_fin(0) for the fin set.
    Subsonic (M<=0.9): Diederich lifting-surface formula.
    Supersonic (AR*beta >= 1): linear theory 4/beta with tip-loss correction.
    In between: linear interpolation (transonic, low-confidence)."""
    cr, ct, s, xs, lm, AR, cos_mc = _fin_geometry(g)

    def dieder(M):
        b = math.sqrt(max(1 - M**2, 1e-6))
        return 2 * math.pi * AR / (2 + math.sqrt(4 + (b * AR / cos_mc) ** 2))

    def supersonic(M):
        b = math.sqrt(M**2 - 1)
        return 4 / b * (1 - 1 / (2 * AR * b))

    c0 = dieder(0.0)
    if mach <= 0.9:
        return dieder(mach) / c0
    M_sup = math.sqrt(1 + (1 / AR) ** 2)   # where AR*beta = 1
    M_sup = max(M_sup, 1.2)
    if mach >= M_sup:
        return supersonic(mach) / c0
    f1 = dieder(0.9) / c0
    f2 = supersonic(M_sup) / c0
    return f1 + (f2 - f1) * (mach - 0.9) / (M_sup - 0.9)


def barrowman(g: Geometry, mach=0.0):
    """Extended-Barrowman CP. Returns (list of components, CNa_total, xcp).
    All CNa referenced to A_ref = pi*d_max^2/4 (180 mm)."""
    d = g.d_max
    comps = []
    # nose: CNa = 2 based on its own base area; CP ~0.5 L for Von Karman (Week 7)
    comps.append(AeroComponent("Nose cone", 2.0 * (g.d_nose_base / d) ** 2, 0.5 * g.L_nose))
    # transition (conical shoulder)
    d1, d2 = g.d_nose_base, g.d_max
    CNa_t = 2.0 * ((d2 / d) ** 2 - (d1 / d) ** 2)
    xt = g.x_trans + g.L_trans / 3 * (1 + (1 - d1 / d2) / (1 - (d1 / d2) ** 2))
    comps.append(AeroComponent("Transition", CNa_t, xt))
    # fins
    cr, ct, s, xs, lm, AR, cos_mc = _fin_geometry(g)
    R = d / 2
    Kfb = 1 + R / (s + R)
    CNa_f0 = Kfb * (4 * g.n_fins * (s / d) ** 2) / (1 + math.sqrt(1 + (2 * lm / (cr + ct)) ** 2))
    CNa_f = CNa_f0 * _fin_compressibility(g, mach)
    # fin CP: Barrowman (subsonic, ~25% MAC) -> moves to ~50% MAC supersonic
    xf_sub = xs * (cr + 2 * ct) / (3 * (cr + ct)) + (cr + ct - cr * ct / (cr + ct)) / 6
    mac = (2 / 3) * (cr + ct - cr * ct / (cr + ct))
    x_mac_le = xs * (cr + 2 * ct) / (3 * (cr + ct))
    xf_sup = x_mac_le + 0.5 * mac
    w = np.clip((mach - 0.9) / (2.0 - 0.9), 0, 1)
    xf = (1 - w) * xf_sub + w * xf_sup
    comps.append(AeroComponent("Fins", CNa_f, g.x_fin_root_le + xf))
    CNa = sum(c.CNa for c in comps)
    xcp = sum(c.CNa * c.xcp for c in comps) / CNa
    return comps, CNa, xcp


# ---------------------------------------------------------------------------
# 5. Vehicle (mass properties vs time)
# ---------------------------------------------------------------------------
@dataclass
class Vehicle:
    geo: Geometry
    motor: Motor
    items: list = field(default_factory=list)

    @property
    def m_dry(self):
        return sum(i.mass for i in self.items)

    @property
    def x_dry(self):
        return sum(i.mass * i.xcg for i in self.items) / self.m_dry

    def mass(self, t):
        return self.m_dry + self.motor.prop_mass(t)

    def xcg(self, t):
        mp = self.motor.prop_mass(t)
        return (self.m_dry * self.x_dry + mp * self.motor.xcg) / (self.m_dry + mp)

    def slices(self, t, n=400):
        """Discretised mass distribution at time t -> (x centres, dm)."""
        edges = np.linspace(0, self.geo.L_total, n + 1)
        xc = 0.5 * (edges[1:] + edges[:-1])
        dm = np.zeros(n)
        parts = [(i.mass, i.x0, i.x1) for i in self.items]
        parts.append((self.motor.prop_mass(t), self.motor.x0, self.motor.x1))
        for m, a, b in parts:
            lo = np.clip(edges[:-1], a, b)
            hi = np.clip(edges[1:], a, b)
            dm += m * (hi - lo) / (b - a)
        return xc, dm

    def pitch_inertia(self, t):
        xc, dm = self.slices(t)
        xg = np.sum(xc * dm) / np.sum(dm)
        return float(np.sum(dm * (xc - xg) ** 2))


def baseline(kind="neutral", airframe_scale=1.0, geo=None, **motor_kw):
    geo = geo or Geometry()
    motor = make_motor(kind, geo, **motor_kw)
    return Vehicle(geo, motor, build_mass_budget(geo, airframe_scale))


# ---------------------------------------------------------------------------
# 6. 2-D point-mass (3-DOF) trajectory, gravity turn, flat-earth x / variable g
# ---------------------------------------------------------------------------
@dataclass
class FlightResult:
    t: np.ndarray
    x: np.ndarray
    z: np.ndarray
    v: np.ndarray
    gamma: np.ndarray
    mach: np.ndarray
    q: np.ndarray
    a_axial: np.ndarray   # sensed axial acceleration (T-D)/m, m/s^2
    thrust: np.ndarray
    drag: np.ndarray
    mass: np.ndarray
    rail_exit_t: float
    rail_exit_v: float

    def summary(self):
        i_ap = int(np.argmax(self.z))
        i_q = int(np.argmax(self.q))
        return {
            "apogee_km": self.z[i_ap] / 1000,
            "t_apogee_s": self.t[i_ap],
            "downrange_km": self.x[i_ap] / 1000,
            "max_mach": float(np.max(self.mach)),
            "max_v": float(np.max(self.v)),
            "max_q_kPa": self.q[i_q] / 1000,
            "t_max_q": self.t[i_q],
            "alt_max_q_km": self.z[i_q] / 1000,
            "mach_max_q": self.mach[i_q],
            "max_g": float(np.max(self.a_axial)) / G0,
            "min_g": float(np.min(self.a_axial)) / G0,
            "rail_exit_v": self.rail_exit_v,
            "rail_exit_t": self.rail_exit_t,
        }


def fly(veh: Vehicle, rail_len=10.0, rail_angle_deg=85.0, dt=0.01, t_max=400.0,
        stop_at_apogee=True):
    g = veh.geo
    A = g.A_ref
    gam0 = math.radians(rail_angle_deg)
    st = np.array([0.0, 0.0, 0.0, gam0])   # x, z, v, gamma
    t = 0.0
    on_rail = True
    rail_t = rail_v = None
    out = {k: [] for k in ["t", "x", "z", "v", "gamma", "mach", "q", "a", "T", "D", "m"]}

    def deriv(t, s, on_rail):
        x, z, v, gm = s
        m = veh.mass(t)
        T = veh.motor.thrust(t)
        _, _, rho, a = atmosphere(z)
        M = v / a
        D = 0.5 * rho * v * v * cd(M, burning=T > 0) * A
        gz = G0 * (R_EARTH / (R_EARTH + z)) ** 2
        dv = (T - D) / m - gz * math.sin(gm)
        if on_rail:
            dv = max(dv, 0.0)
            dg = 0.0
        else:
            dg = -gz * math.cos(gm) / max(v, 1.0)
        return np.array([v * math.cos(gm), v * math.sin(gm), dv, dg]), (m, T, D, M, 0.5 * rho * v * v)

    while t < t_max:
        k1, aux = deriv(t, st, on_rail)
        m, T, D, M, q = aux
        for key, val in zip(out.keys(), [t, st[0], st[1], st[2], st[3], M, q, (T - D) / m, T, D, m]):
            out[key].append(val)
        k2, _ = deriv(t + dt / 2, st + dt / 2 * k1, on_rail)
        k3, _ = deriv(t + dt / 2, st + dt / 2 * k2, on_rail)
        k4, _ = deriv(t + dt, st + dt * k3, on_rail)
        st = st + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t += dt
        if on_rail and math.hypot(st[0], st[1]) >= rail_len:
            on_rail = False
            rail_t, rail_v = t, st[2]
        if stop_at_apogee and not on_rail and st[3] < 0 and t > veh.motor.t_burn:
            break
        if t > veh.motor.t_burn + 5:
            dt = 0.05
    arr = {k: np.array(v) for k, v in out.items()}
    return FlightResult(arr["t"], arr["x"], arr["z"], arr["v"], arr["gamma"], arr["mach"], arr["q"],
                        arr["a"], arr["T"], arr["D"], arr["m"], rail_t, rail_v)


def static_margin(veh: Vehicle, t, mach):
    _, _, xcp = barrowman(veh.geo, mach)
    return (xcp - veh.xcg(t)) / veh.geo.d_max, xcp
