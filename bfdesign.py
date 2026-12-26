"""
Design check (v6): tuyeres and raceway, furnace size numbers and a list of checks with traffic lights.

Formulas
  tuyere velocity       u_t = Q_blast,actual / (n pi d_t^2 / 4)            (blast at T_b and the blast pressure)
  kinetic energy        E = 1/2 m_dot u_t^2 per tuyere
  raceway depth         D_R = 0.409 pf^0.693 d_t                            (ISIJ Int. 62 (2022) No. 3, Eq. 2)
                        pf = rho_g u_t^2 / (g rho_c d_c)   [definition ASSUMED: with typical coke it reproduces the
                        1.66 m reported in that paper for a 114 mm tuyere at about 220 m/s]
  bosh gas volume       raceway gas (blast + O2 + coal + moisture), Nm3/min; index = per m2 of hearth area
  flame temperature     RAFT = theoretical flame temperature of the model (Eq. 91, v6 PCI correction)

Check limits come from the literature where a source is given; the others are marked as rules of thumb.
"""
import math
import numpy as np
import bfmodel as m

SOURCES = {
    "geerdes": "Geerdes et al., operating window cited in ISIJ Int. 64 (2024) 1945: RAFT ≥ 2050 °C, top gas ≥ 110 °C",
    "tamura": "Tamura et al., Tetsu-to-Hagane 73 (1987) 1980: fine coke builds up when the raceway is deeper than 1.3 m",
    "isij2022": "ISIJ Int. 62 (2022) No. 3: raceway depth correlation; about 220 m/s tuyere velocity in that furnace",
    "lecture": "Ironmaking lecture data: productivity ≈ 1.0 t/m³·day (1960) and ≈ 2.6 (1990–2000), working volume",
    "geerdes_book": "Geerdes et al., Modern Blast Furnace Ironmaking: vertical gas velocity about 2–5 m/s",
    "physics": "physics (gas force against burden weight); the margins 0.6 / 0.8 are a rule of thumb [ASSUMED]",
}


def working_volume(geo, n=600):
    """m3 from the stock line to the tuyere level."""
    zz = np.linspace(0, geo["H"], n)
    return float(np.trapezoid([m.area(z, geo) for z in zz], zz))


def tuyere_raceway(res):
    """Tuyere and raceway numbers of a result (1-D or 2-D)."""
    P = res["P_used"]; parts = res["rings"] if res.get("dim") == "2D" else [res]
    p0 = parts[0]
    Pb = float(p0["P"][-1])                                         # kgf/m2 abs at the tuyere level
    n_t, d_t = int(P.get("n_tuyeres", 24)), float(P.get("d_tuyere", 0.17))
    Fb = P["Fb"]                                                    # Nm3/min dry blast (+ O2 enrichment counted in it)
    O2 = 0.21 + P["O2_enrich"]; N2 = 0.79 - P["O2_enrich"]
    H2O_kg = Fb * P["Vb"] / 1000.0 / 60.0                          # kg/s moisture
    m_dot = Fb / 60.0 * (O2 * 32 + N2 * 28) / m.NM3 + H2O_kg       # kg/s
    Q_N = Fb / 60.0 + H2O_kg / 18.0 * m.NM3                         # Nm3/s
    Q = Q_N * P["Tb"] / 273.0 * m.P_ATM / Pb                        # m3/s actual
    A_t = n_t * math.pi * d_t ** 2 / 4
    u = Q / A_t
    rho = m_dot / Q
    E = 0.5 * m_dot / n_t * u ** 2 / 1000.0                         # kJ/s per tuyere
    pf = rho * u ** 2 / (9.81 * P["rho_c"] * P["dc"])
    D_R = 0.409 * pf ** 0.693 * d_t
    rw = m.raceway_conditions(P, float(p0["t"][-1]))
    n_bosh = rw["n_raceway"] - P.get("hearth_CO", 0.0)
    BGV = n_bosh * m.NM3 / 60.0                                     # Nm3/min
    A_h = math.pi * P["geo"]["D_hearth"] ** 2 / 4
    return dict(Pb=Pb, n=n_t, d=d_t, u=u, E=E, pf=pf, D_R=D_R, RAFT=rw["Tt"], BGV=BGV, BGI=BGV / A_h,
                m_dot=m_dot, Q=Q, rho=rho, A_h=A_h)


def checks(res):
    """Rows (group, item, value, reference, status, source). status: ok, caution, warning, info."""
    P = res["P_used"]; geo = P["geo"]; parts = res["rings"] if res.get("dim") == "2D" else [res]
    Wp = sum(r["mb"]["Wp"] for r in parts)
    tr = tuyere_raceway(res)
    V = working_volume(geo); A_h = tr["A_h"]
    prod = Wp * 24 / 1000 / V
    rows = []
    add = lambda *a: rows.append(a)
    # ---- size and production
    add("Size", "Working volume (stock line → tuyeres)", f"{V:.0f} m³", "", "info", "")
    add("Size", "Hearth diameter / area", f"{geo['D_hearth']:.2f} m / {A_h:.1f} m²", "", "info", "")
    add("Production", "Hot metal", f"{Wp / 1e3:.1f} t/hr = {Wp * 24 / 1e3:.0f} t/day", "", "info", "")
    st = "ok" if prod >= 1.8 else "caution" if prod >= 1.0 else "warning"
    add("Production", "Productivity (per working volume)", f"{prod:.2f} t/m³·day", "≈ 1.0 (1960s) … 2.6 (modern)", st, SOURCES["lecture"])
    add("Production", "Productivity (per hearth area)", f"{Wp * 24 / 1e3 / A_h:.1f} t/m²·day", "", "info", "")
    coke = P["W_coke"] / (Wp / 1e3); pci = P.get("W_pci", 0.0) / (Wp / 1e3); oil = P["W_oil"] / (Wp / 1e3)
    add("Production", "Coke / coal (PCI) / oil rate", f"{coke:.0f} / {pci:.0f} / {oil:.0f} kg/t", "", "info", "")
    # ---- tuyeres and raceway
    add("Tuyeres", "Tuyeres", f"{tr['n']} × {tr['d'] * 1000:.0f} mm", "", "info", "")
    add("Tuyeres", "Blast pressure at the tuyeres", f"{tr['Pb'] / 1e4:.2f} kgf/cm² abs", "", "info", "")
    add("Tuyeres", "Tuyere velocity", f"{tr['u']:.0f} m/s", "about 220 m/s in a modern furnace (example)", "info", SOURCES["isij2022"])
    add("Tuyeres", "Kinetic energy per tuyere", f"{tr['E']:.0f} kJ/s", "", "info", "")
    st = "caution" if tr["D_R"] > 1.3 else "ok"
    add("Raceway", "Raceway depth", f"{tr['D_R']:.2f} m ({100 * tr['D_R'] / (geo['D_hearth'] / 2):.0f} % of the hearth radius)",
        "≤ 1.3 m", st, SOURCES["tamura"] + "; " + SOURCES["isij2022"])
    T_raft = tr["RAFT"] - 273.15
    add("Raceway", "Flame temperature (RAFT)", f"{T_raft:.0f} °C", "≥ 2050 °C (modern window)",
        "ok" if T_raft >= 2050 else "caution" if T_raft >= 1900 else "warning", SOURCES["geerdes"])
    add("Raceway", "Bosh gas volume / index", f"{tr['BGV']:.0f} Nm³/min / {tr['BGI']:.0f} m/min", "", "info", "")
    # ---- gas flow and burden
    T0 = float(np.sum([r["T"][0] * r["F"][0] for r in parts]) / np.sum([r["F"][0] for r in parts])) - 273.15
    add("Gas", "Top gas temperature", f"{T0:.0f} °C", "≥ 110 °C", "ok" if T0 >= 110 else "warning", SOURCES["geerdes"])
    u_max = max(float(np.max(r["u_gas"])) for r in parts)
    add("Gas", "Highest superficial gas velocity", f"{u_max:.1f} m/s", "about 2–5 m/s", "ok" if u_max <= 5.0 else "caution",
        SOURCES["geerdes_book"])
    dP = max(float(r["P"][-1] - r["P"][0]) for r in parts)
    W_bed = max(float(np.trapezoid(r["rhob"], r["Z"])) for r in parts)      # kg/m2 burden above the tuyeres
    lift = dP / W_bed
    st = "ok" if lift < 0.6 else "caution" if lift < 0.8 else "warning"
    add("Burden", "Gas pressure drop / burden weight", f"{dP:.0f} / {W_bed:.0f} kgf/m² = {lift:.2f}", "< 0.6 good, > 0.8 risk of hanging",
        st, SOURCES["physics"])
    h = res.get("hearth")
    if h:
        st = "ok" if 1693 <= h["T_hm"] <= 1793 else "caution"
        add("Hot metal", "Hot metal temperature / Si", f"{h['T_hm']:.0f} K / {h['Si']:.2f} %", "about 1723 K (plant B.F. A)", st,
            "B.F. (A) plant data, Muchi (1967)")
    if res.get("dim") == "2D":
        add("2-D", "Burden distribution", P.get("oc_profile", "uniform"), "", "info", "")
    return rows
