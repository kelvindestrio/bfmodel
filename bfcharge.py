"""
Burden distribution from the charging program (v6).

The throat is axisymmetric. Each dump of coke or ore leaves the charging device (rotating chute of a bell-less top,
or a bell), flies to the burden surface, and forms a heap with the material's angle of repose. Several full charges
are laid one after another, the burden descending evenly between charges, until the surface shape no longer changes.
The ore and coke layer thicknesses of the last charge give the ore share along the radius, which the 2-D model uses
instead of an assumed profile.

Physics used (standard mechanics, no fitted constants):
  chute:  v_exit^2 = v0^2 + 2 g L (cos a - mu sin a)      (a = chute angle from the vertical, mu = friction)
  bell:   v_exit^2 = v0^2 + 2 g L_b (sin b - mu cos b)    (b = bell slope from the horizontal)
  flight: free fall (no drag), landing where the trajectory meets the current burden surface
  heap:   surface = min(old surface, peak + tan(repose) |r - r_landing|), peak set by the dump volume

Inputs that are not in the papers and are assumed here (typical values, change them in the program):
chute length, pivot height, friction, entry velocity, angles of repose, the charging program itself.
"""
import math
import numpy as np

G = 9.81

DEFAULT_PROGRAM = {   # bell-less top: (chute angle from vertical in degrees, share of the material's volume)  [ASSUMED]
    "coke": [(46.0, 0.25), (43.0, 0.25), (40.0, 0.20), (36.0, 0.15), (26.0, 0.10), (12.0, 0.05)],
    "ore": [(49.0, 0.30), (47.0, 0.30), (45.0, 0.25), (42.0, 0.15)],
}

DEFAULTS = dict(device="chute",      # "chute" (bell-less top) or "bell"
                chute_length=3.5,    # m                                                   [ASSUMED]
                pivot_height=3.0,    # m chute pivot (or bell bottom) above the stock line [ASSUMED]
                mu=0.3,              # friction material / chute                           [ASSUMED]
                v0=2.5,              # m/s velocity entering the chute or the bell         [ASSUMED]
                repose_coke=36.0,    # degrees angle of repose                             [ASSUMED, typical]
                repose_ore=32.0,     # degrees                                             [ASSUMED, typical]
                bell_diameter=4.5,   # m (bell top only)                                   [ASSUMED]
                bell_angle=53.0,     # degrees from the horizontal (bell top only)         [ASSUMED]
                bell_length=1.2,     # m sliding length on the bell (bell top only)        [ASSUMED]
                n_charges=8)         # charges laid before the result is taken


def _exit(c, angle_deg):
    """Start point (radius, depth below the pivot) and velocity components (radial, downward) of one dump."""
    if c["device"] == "bell":
        b = math.radians(c["bell_angle"])
        v2 = c["v0"] ** 2 + 2 * G * c["bell_length"] * (math.sin(b) - c["mu"] * math.cos(b))
        v = math.sqrt(max(v2, 0.01))
        return c["bell_diameter"] / 2, 0.0, v * math.cos(b), v * math.sin(b)
    a = math.radians(angle_deg)
    L = c["chute_length"]
    v2 = c["v0"] ** 2 + 2 * G * L * (math.cos(a) - c["mu"] * math.sin(a))
    v = math.sqrt(max(v2, 0.01))
    return L * math.sin(a), L * math.cos(a), v * math.sin(a), v * math.cos(a)


def landing_radius(c, angle_deg, r, z_surf, R):
    """Radius where the material lands on the surface (depth z_surf(r) below the pivot)."""
    r0, z0, vr, vz = _exit(c, angle_deg)
    for t in np.linspace(0.0, 3.0, 3001):
        rr = r0 + vr * t; zz = z0 + vz * t + 0.5 * G * t * t
        if rr >= R:
            return R                                                    # hits the wall: slides down at the wall
        if zz >= np.interp(rr, r, z_surf):
            return rr
    return min(r0 + vr * 3.0, R)


def _deposit(r, z_old, r_land, volume, repose_deg):
    """New surface after a heap of 'volume' m3 lands at r_land (bisection on the peak depth)."""
    s = math.tan(math.radians(repose_deg))
    w = 2 * np.pi * r                                                  # ring area weight
    def vol(zp):
        z_new = np.minimum(z_old, zp + s * np.abs(r - r_land))
        return float(np.trapezoid((z_old - z_new) * w, r)), z_new
    lo, hi = float(z_old.min()) - 30.0, float(z_old.max()) + 1.0     # lo: very high peak (big volume), hi: no volume
    for _ in range(80):
        mid = 0.5 * (lo + hi); v, _ = vol(mid)
        if v > volume:
            lo = mid
        else:
            hi = mid
    return vol(0.5 * (lo + hi))[1]


def charge_profile(R, V_coke, V_ore, program=None, settings=None, n_r=241):
    """Lay several charges and return the radial profile of the last one.
    R: throat radius (m); V_coke, V_ore: bed volumes per charge (m3).
    Returns dict(r, r_norm, surface, t_coke, t_ore, ore_share, landing)."""
    c = dict(DEFAULTS, **(settings or {})); prog = program or DEFAULT_PROGRAM
    r = np.linspace(0.0, R, n_r)
    z = np.full(n_r, c["pivot_height"])                               # flat surface at the stock line
    mean_t = (V_coke + V_ore) / (np.pi * R ** 2)
    landing = {}
    for n in range(int(c["n_charges"])):
        z_start = z.copy()
        for mat, V in (("coke", V_coke), ("ore", V_ore)):
            dumps = prog.get(mat, [])
            tot = sum(w for _, w in dumps) or 1.0
            z_before = z.copy()
            for ang, wgt in dumps:
                rl = landing_radius(c, ang, r, z, R)
                landing[(mat, ang)] = rl
                z = _deposit(r, z, rl, V * wgt / tot, c["repose_" + mat])
            if mat == "coke":
                t_coke = z_before - z
            else:
                t_ore = z_before - z
        z = z + mean_t                                                 # burden descends evenly by one charge
    surf = z - mean_t                                                  # surface right after the last charge
    share = np.where(t_ore + t_coke > 1e-6, t_ore / np.maximum(t_ore + t_coke, 1e-9), 0.0)
    return dict(r=r, r_norm=r / R, surface=c["pivot_height"] - surf, t_coke=t_coke, t_ore=t_ore, ore_share=share,
                landing={f"{k[0]} {k[1]:.0f}°": v for k, v in landing.items()}, settings=c, program=prog,
                mean_thickness=mean_t)


def ring_ore_factors(prof, n):
    """Ore share of each of n equal-area rings relative to the area-weighted mean (ring 1 = centre), from a profile.
    Layers are assumed to keep their relative radial position r/R as the burden descends."""
    rn, x = prof["r_norm"], prof["ore_share"]
    w = 2 * rn
    f = []
    for k in range(n):
        a, b = math.sqrt(k / n), math.sqrt((k + 1) / n)
        sel = (rn >= a) & (rn <= b)
        f.append(float(np.trapezoid((x * w)[sel], rn[sel]) / max(np.trapezoid(w[sel], rn[sel]), 1e-12)))
    f = np.clip(np.array(f), 0.05, None)
    mean = float(np.trapezoid(x * w, rn) / np.trapezoid(w, rn))
    return f / max(mean, 1e-9)


def profile_for(P):
    """Charging profile of a parameter set (bed volumes per charge, throat diameter, P['charging'] settings)."""
    vol = P["bed_volumes"]; V_coke = vol["coke"]; V_ore = sum(v for k, v in vol.items() if k != "coke")
    ch = P.get("charging", {})
    return charge_profile(P["geo"]["D_throat"] / 2, V_coke, V_ore, ch.get("program"), ch.get("settings"))
