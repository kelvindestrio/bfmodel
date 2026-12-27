"""Blast furnace upper-zone model - the model only, no plots.

Two independent choices:
  MODEL (which physics)
    "1967"   Muchi (1967), Trans. ISIJ 7, 223-237                     the original model, reactions R1-R6
    "1970a"  Yagi & Muchi (1970), Trans. ISIJ 10, 181-187 "Improved"   + water gas shift rate R7, silica reduction R8,
                                                                         H2 utilisation, h_p choice, C_s per component
    "1970b"  Yagi & Muchi (1970), Trans. ISIJ 10, 392-405              1970a + gas pressure in the rates + 1970b k1, k2
  MODE (what to do)
    "analyse"   the charge rates are inputs -> profiles inside the furnace           (solve_furnace)
    "estimate"  the charge rates are results -> pig iron rate and carbon ratio        (solve_productivity, 1970b Section IV)
Units as in the papers: m, hr, kcal, K, kmol, Nm3, kgf/m2.
Main entry points:
    P = make_parameters("A", model="1967")    # all inputs of B.F. (A) (or "D"); the model changes only the physics switches
    res = solve(P, mode="analyse")            # or mode="estimate"
    summary(res), conservation_checks(res), burden_composition(res)
make_parameters("A", "1967") + mode "analyse" gives exactly the 1967 notebook (B.F. (A): T0 = 593.7 K).
"""
import numpy as np
if not hasattr(np, "trapezoid"):      # NumPy 1.x (e.g. older Anaconda) has only np.trapz
    np.trapezoid = np.trapz

import pandas as pd

from scipy.integrate import solve_ivp

import time, warnings

warnings.filterwarnings("ignore")

pd.set_option("display.precision", 4)

R_CAL = 1.987
HEARTH_V5 = dict(eta_Si=1.3938e16, eta_Mn=4.3659e7, phi_rw=1.7827)   # set by bfhearth.calibrate_hearth on B.F. (A), 1970b, analyse (v5.0)
K2_E_HIGH = 90000.0   # cal/mol, v5 kinetics option "high_E": solution loss starts later (~1150-1200 K) [ASSUMED]
T_MATCH = 1500.0      # K, the "high_E" k2 equals the paper k2 at this temperature

R_ATM = 0.08205

P_ATM = 10332.0

GC    = 9.80665 * 3600**2

NM3   = 22.4

M = dict(Fe=55.85, C=12.011, O=16.0, Fe2O3=159.69, FeO=71.85, CaCO3=100.09, CaO=56.08, Mn=54.94, Si=28.09,
         SiO2=60.08, MnO=70.94, H2=2.016)

ASSUMPTIONS = []

def note(tag, item, value, reason):
    """Record an assumed or unclear value (only once)."""
    if not any(a["item"] == item for a in ASSUMPTIONS):
        ASSUMPTIONS.append(dict(tag=tag, item=item, value=value, reason=reason))

def complete_geometry(geo):
    """Add the depths of the zone boundaries and the total height H."""
    geo["z_belly_top"]   = geo["L_shaft"]
    geo["z_bosh_top"]    = geo["z_belly_top"] + geo["L_belly"]
    geo["z_bosh_bottom"] = geo["z_bosh_top"] + geo["L_bosh"]
    geo["H"]             = geo["z_bosh_bottom"] + geo["L_below_bosh"]
    return geo

GEOMETRY_A = complete_geometry(dict(L_throat=0.0, D_throat=6.7, D_belly=10.0, D_hearth=9.0,          # [PAPER Fig. 5]
                                    L_shaft=18.7, L_belly=2.5, L_bosh=3.5, L_below_bosh=0.55))

GEOMETRY_D = complete_geometry(dict(L_throat=1.85, D_throat=7.2, D_belly=10.8, D_hearth=9.8,         # [PAPER Fig. 5]
                                    L_shaft=19.15, L_belly=2.7, L_bosh=3.34, L_below_bosh=0.86))

def diameter(z, geo):
    """Inner diameter D_z (m) at depth z (m).   [PAPER Fig. 5; formula below Eq. 76]
    v8.3: a solid stream tube of the Yagi grid model carries its own area profile geo["_A"] = (Z, A); its diameter is
    then that of a circle with the same area."""
    if "_A" in geo:
        Zs, As = geo["_A"]
        return float(np.sqrt(4.0 * np.interp(z, Zs, As) / np.pi))
    if z <= geo["L_throat"]:                     # straight throat
        return geo["D_throat"]
    if z <= geo["z_belly_top"]:                  # shaft: linear widening
        return geo["D_throat"] + (geo["D_belly"] - geo["D_throat"]) * (z - geo["L_throat"]) / (geo["L_shaft"] - geo["L_throat"])
    if z <= geo["z_bosh_top"]:                   # belly: constant
        return geo["D_belly"]
    if z <= geo["z_bosh_bottom"]:                # bosh: linear narrowing
        return geo["D_belly"] - (geo["D_belly"] - geo["D_hearth"]) * (z - geo["z_bosh_top"]) / geo["L_bosh"]
    return geo["D_hearth"]

def area(z, geo):
    """Cross-sectional area A_z = pi D_z^2 / 4 (m2)."""
    return np.pi * diameter(z, geo) ** 2 / 4

def injectants(P):
    """What the tuyere injectants (oil, v6 also pulverised coal) bring, kmol/hr: C, H2, O2 (as O2), N2, H2O; ash kg/hr."""
    c = P.get("pci", {}); W = P.get("W_pci", 0.0)
    return dict(C=P["W_oil"] * P["beta_C_oil"] / M["C"] + W * c.get("C", 0.0) / M["C"],
                H2=P["W_oil"] * P["beta_H_oil"] / M["H2"] + W * c.get("H", 0.0) / M["H2"],
                O2=W * c.get("O", 0.0) / 32.0, N2=W * c.get("N", 0.0) / 28.0, H2O=W * c.get("H2O", 0.0) / 18.0,
                ash=W * c.get("ash", 0.0))


def pci_oxides(P):
    """kg/hr of each oxide brought by the coal ash (PCI)."""
    ash = P.get("W_pci", 0.0) * P.get("pci", {}).get("ash", 0.0)
    return {k: ash * v for k, v in P.get("pci_ash", {}).items()}


def wall_area(geo, n=2000):
    """Inner wall area A_w (m2) from S.L. to T.L. = sum of thin conical rings."""
    zz = np.linspace(0, geo["H"], n)
    r = np.array([diameter(z, geo) for z in zz]) / 2
    return float(np.sum(np.pi * (r[1:] + r[:-1]) * np.hypot(np.diff(zz), np.diff(r))))

def make_parameters(furnace="A", model="1967"):
    """All inputs of the model for B.F. (A) or B.F. (D), with the physics of model "1967", "1970a" or "1970b".
    The operating inputs (top pressure, blast, charge, ...) are the same for every model."""
    P = _base_parameters(furnace)
    return apply_model(P, model)

def _base_parameters(furnace="A"):
    """The 1967 inputs (operation, burden, particles, thermal data) and the 1967 switches."""
    P = dict(name=furnace)
    if furnace == "A":
        P["geo"] = GEOMETRY_A
        # ---- 1. operation ----
        P.update(Fb=2942.0,          # Nm3/min dry blast used in the model                   [PAPER Tables 2, 3]
                 Tb=1366.0,          # K blast temperature (1093 C)                           [PAPER Tables 1, 5]
                 Vb=23.2,            # g H2O per Nm3 blast                                    [PAPER Table 3]
                 W_oil=7615.0,       # kg/hr heavy oil                                        [PAPER Table 3]
                 P0=1.433e4)         # kgf/m2 abs. at top of bed (0.4 kg/cm2 gauge)           [PAPER Table 1; PAPER 2]
        # ---- 2. burden flows, kg/hr ----                                                    [PAPER Table 3]
        P.update(W_coke=68.0e3, W_dust=4222.0, W_lime=11.226e3, W_metal_Fe=1456.0, W_Mn_ore=2927.0,
                 W_ore=230.63e3, W_silica=0.0)
        # ---- 3. compositions (mass fractions) ----                                          [PAPER Tables 3, 5]
        P["ore"]    = dict(TFe=0.5911, FeO=0.1122, SiO2=0.0542, CaO=0.0454, MgO=0.0088, MnO=0.0036, Al2O3=0.0217, TiO2=0.0056)
        P["coke"]   = dict(C=0.8942, SiO2=0.0399, CaO=0.0066, MgO=0.0025, MnO=0.00065)
        P["Mn_ore"] = dict(TFe=0.1701, SiO2=0.1040, CaO=0.0081, MgO=0.0029, MnO=0.3944, Al2O3=0.0654)
        P["lime"]   = dict(SiO2=0.0143, CaO=0.5457)
        P["dust"]   = dict(TFe=0.3486, FeO=0.0536, C=0.2750, SiO2=0.06672, CaO=0.04529, MgO=0.00875, MnO=0.01732,
                           Al2O3=0.03489, TiO2=0.00425)
        P["pig"]    = dict(C=0.0459, Fe=0.9407, Mn=0.0076, Si=0.0058)
        P.update(t_pig=1723.0, t_slag=1753.0)                                                  # K  [PAPER Table 5]
        # ---- 4. bed and particles ----
        P.update(Fs=271.7,           # m3(bed)/hr solid volume flow (constant)                [PAPER Table 2]
                 dp=2.97e-2,         # m mean particle diameter of the burden (Eq. 82)       [PAPER Table 2]
                 rho_b0=1156.0,      # kg/m3(bed) bulk density at the top                     [PAPER Table 2]
                 Ch0=4.505,          # kmol Fe2O3/m3(bed) at the top (all Fe as hematite)     [PAPER Table 2]
                 CL0=0.4281,         # kmol CaCO3/m3(bed) at the top                          [PAPER Table 2]
                 dp_ore=19.35e-3,    # m ore/sinter diameter                                  [PAPER 2, 4]
                 N_ore=4.49e4,       # ore particles per m3 bed                               [PAPER Section II-1, p. 224]
                 dc=5.30e-2,         # m coke diameter                                        [PAPER Table 1]
                 dp_lime=3.31e-2)    # m limestone diameter                                   [PAPER Table 1]
        P["bed_volumes"] = dict(sinter=12.22, ore=4.98, metal=0.10, lime=1.04, Mn_ore=0.24, coke=21.10)   # m3 per charge [Table 1]
        P["coke_mass_per_charge"] = 10.10e3                                                    # kg [Table 1]
        # ---- 5. thermal ----
        P.update(L_fusion=19.23e6,                   # kcal/hr total heat of fusion            [PAPER Table 2]
                 Twi=26 + 273.15, Twe=32 + 273.15,   # K cooling water in / out                [PAPER Table 2]
                 gamma_lambda=0.4577 * 0.9796,       # gamma*lambda of Eq. 89                  [PAPER Table 6]
                 Cs_a=0.1897, Cs_b=3.147e-5)         # C_s = a + b t, kcal/(kg K)              [PAPER Eq. 79]
    elif furnace == "D":
        P = _base_parameters("A"); P["name"] = "D"; P["geo"] = GEOMETRY_D
        N_A, dA = P["N_ore"], P["dp_ore"]; vol_A = dict(P["bed_volumes"])
        P.update(Fb=2837.0, Tb=1195.0, Vb=35.5, W_oil=0.0, P0=(0.596 + 1.033) * 1e4)                 # [Tables 1, 2, 5]
        P.update(W_coke=69.4e3, W_dust=2059.0, W_lime=12.7e3, W_metal_Fe=0.0, W_Mn_ore=4376.0, W_ore=195.5e3,
                 W_silica=0.203e3 * 155 / 24)                                                         # [Tables 1, 3]
        P["ore"]    = dict(TFe=0.59005, FeO=0.1025, SiO2=0.06428, CaO=0.05538, MgO=0.01549, MnO=0.0029, Al2O3=0.01964, TiO2=0.0012)
        P["coke"]   = dict(C=0.8730, SiO2=0.0525, CaO=0.0035, MgO=0.0019, MnO=0.0010)
        P["Mn_ore"] = dict(TFe=0.1493, SiO2=0.2702, CaO=0.0083, MgO=0.00497, MnO=0.3004, Al2O3=0.04313)
        P["lime"]   = dict(SiO2=0.0282, CaO=0.5318)
        P["dust"]   = dict(TFe=0.3426, FeO=0.0436, C=0.2780, SiO2=0.0779, CaO=0.0306, MgO=0.0093, MnO=0.0108, Al2O3=0.0201, TiO2=0.0012)
        P["pig"]    = dict(C=0.0478, Fe=0.9346, Mn=0.0100, Si=0.0076)
        P.update(t_pig=1750.0, t_slag=1780.0)
        P.update(Fs=223.8, dp=2.59e-2, rho_b0=1297.0, Ch0=4.852, CL0=0.5846, L_fusion=18.32e6,
                 Twi=28 + 273.15, Twe=32 + 273.15, gamma_lambda=0.4480 * 0.9808, Cs_a=0.1913, Cs_b=3.464e-5)  # [Tables 2, 6; Eq. 80]
        P["dp_ore"] = (1.73 * 14.934 + 2.11 * 2.051) / (14.934 + 2.051) / 100       # volume-weighted sinter/ore [Table 1]
        P.update(dc=5.63e-2, dp_lime=1.85e-2)
        P["bed_volumes"] = dict(sinter=14.934, ore=2.051, metal=0.0, lime=1.213, Mn_ore=0.387, silica=0.119, coke=15.951)
        P["coke_mass_per_charge"] = 11.006e3
        # ore particle number not given for D: scale the A value with bed volume and size
        nA = (vol_A["sinter"] + vol_A["ore"]) / sum(vol_A.values()) / dA ** 3
        nD = (P["bed_volumes"]["sinter"] + P["bed_volumes"]["ore"]) / sum(P["bed_volumes"].values()) / P["dp_ore"] ** 3
        P["N_ore"] = N_A * nD / nA
        note("[ASSUMED]", "N_ore for B.F. (D)", f"{P['N_ore']:.3g}", "not given; scaled from A by bed volume and size")
        note("[CHECK SCAN]", "B.F. (D) humidity", "35.5 g/Nm3 (Table 1)", "Table 3 shows 15.3; 35.5 reproduces Table 4")
        return add_derived(P)
    # ---- values common to both furnaces ----
    # ---- v6: pulverised coal injection (PCI) and tuyeres (off / not given in the papers) ----
    P.update(W_pci=0.0,               # kg/hr pulverised coal through the tuyeres (0 = no PCI, as in the papers)
             pci=dict(C=0.78, H=0.045, O=0.06, N=0.015, S=0.005, ash=0.085, H2O=0.01),   # coal, mass fractions [ASSUMED typical]
             pci_ash=dict(SiO2=0.50, Al2O3=0.32, CaO=0.06, MgO=0.02, Fe2O3=0.10),          # coal ash, mass fractions [ASSUMED]
             t_pci=353.0,             # K coal temperature at injection                                   [ASSUMED]
             dH_pci=1000.0,           # kJ/kg heat to decompose the coal into C, H2, O, N (endothermic)   [ASSUMED, typical]
             n_tuyeres=24, d_tuyere=0.17,   # number and inner diameter (m) of the tuyeres (~230 m/s)    [ASSUMED, not in the papers]
             stockline=1.5)           # m stock line below the top of the throat (charging model)         [ASSUMED]
    P.update(beta_C_oil=0.86, beta_H_oil=0.118, t_oil=350.0, O2_enrich=0.0,       # [PAPER Tables 3, 5]
             eps_p_ore=0.278, eps_c=0.45, eps_p_lime=0.20,                         # [PAPER 3 Table 1; Sections II-2, II-4]
             t_melt=1673.0, T_feed=298.0)                                          # [PAPER Section III-1]
    # ---- hearth (bfhearth.py) and 2-D (bf2d.py) inputs ----
    P.update(hearth=True,             # hot metal T and composition from the hearth pool (False: the pig inputs are used)
             Q_hearth=2.0e6,          # kcal/hr heat lost through hearth walls and bottom           [ASSUMED]
             hearth_depth=3.0,        # m tuyeres -> hearth bottom (drawing only, mixed pool)        [ASSUMED]
             liquid_level=1.5,        # m average liquid level above the bottom (drawing only)       [ASSUMED]
             n_rings=8,               # 2-D: number of equal-area rings from the axis to the wall
             oc_profile="uniform",    # 2-D: ore/coke along the radius: uniform, centre coke, wall coke
             heat_method="coupled",   # hot metal heat balance: "coupled" (v5: hearth pool coupled to the bosh gas, default),
                                      # "paper" (v4 hearth pool) or "rist" (v4 Rist lower zone)
             wall_loss_solid=0.0,     # v6.3: share of the wall heat loss taken from the burden (0 = paper: all from the gas)
             rxn_heat_gas=0.0,        # v6.3: share of the ore-reduction and shift heat given to the gas (0 = paper: all to the solid)
             kinetics="paper",        # solution loss k2: "paper" (as the model chosen) or "high_E" (v5 option, starts later)
             eta_Si=HEARTH_V5["eta_Si"], eta_Mn=HEARTH_V5["eta_Mn"], phi_rw=HEARTH_V5["phi_rw"],   # hearth constants (coupled)
             T_R=1273.0,              # K Rist: temperature of the thermal reserve zone (top of the lower zone)
             rist_wall_share=0.5,     # -  Rist: share of the shaft wall loss that is below the reserve zone
             T_hm_target=1723.0,      # K Rist + Estimate: hot metal temperature that the charge must give
             wall_layer=1.0,          # m 2-D: the wall heat loss is spread over the rings within this distance of the wall
             t_soften=1373.0,         # K solid temperature where the burden starts to soften (top of the cohesive zone, plots only)
             oc_strength=0.2,         # 2-D: how strong the profile is (0 = uniform, 0.5 = ore share 50 % lower/higher)
             gas_flow="split",        # 2-D gas: "split" (v4-v7: blast shared for the same pressure drop, gas straight up in
                                      # every ring) or "yagi" (v8: 2-D Ergun pressure field, gas also flows sideways,
                                      # Yagi, Takeda & Omori, Trans. ISIJ 22 (1982) 884)
             cz_layers=True,          # v8 yagi: layered cohesive band (ore layers nearly closed, coke 'windows' open)
             cz_voidage=0.10,         # -  v8 yagi: voidage of the softened ore layers [Yagi 1982, Table 2]
             raceway_zone=0.3,        # m  v8 yagi: height above the tuyeres kept as open coke (raceway)
             yagi_iter=14,            # v8 yagi: most rounds of ring model <-> 2-D gas flow
             n_cols=32,               # v8.1 2-D grid (Yagi 1982): number of equal-width columns, centre -> wall (v9: 32)
             band_relax=0.25, source_relax=0.5,
             layers=True,             # v8.3 grid: ore and coke layers in every cell (False: mixed bed)
             deadman=True, dm_radius=0.5, dm_height=3.0,
             cz_mode="graded",        # v8.5 grid: ore layers close from softening (t_soften) to melting; "melting" = v8.3
             eps_ore=0.36, eps_coke=0.45,   # v8.5 grid: layer voidages for the gas flow [Yagi 1982, Table 2]
             layer_scale=2.0,         # v8.5 grid: layer thickness x this (1 = one charge per ore + coke pair; v9: 2)
             yagi_start_rings=8,      # v9: rings of step 2 (1-D -> rings -> Yagi grid)
             grid_rows=301)           # v9: rows of the Yagi grid (the 1-D and ring steps use the solver's height points)
    # ---- 6. model switches (default = pure 1967) ----
    P.update(k2_A=2.99e13, k2_E=80000.0,        # solution-loss k2, Eq. 25  (Paper 4: 1e12, 59000)
             pressure_in_rates=False,           # 1967: 273 x / 22.4 t ; Paper 4: x P' 273 / 22.4 t
             hp_factor=1.0)                     # multiplies h_p of Eq. 81
    # ---- 6b. switches added by the 1970 papers (values here = model "1967") ----
    P.update(model="1967",
             k1_A=347.0,                        # k1 = k1_A exp(-3460/t): 1967 Eq. 13 (1970b Eq. 32 prints exp(6.3586) = 577.6)
             wgs_rate=False,                    # False: CO + H2O = CO2 + H2 at equilibrium (1967 Eq. 77); True: rate R7 (1970a Eqs. 6-8)
             silica=False,                      # True: silica reduction R8 in the molten zone (1970a Eqs. 3-4)
             cs_model="linear",                 # "linear": C_s = a + b t (1967 Eq. 79); "components": per component (1970a Eqs. 18-38)
             hp_model="single",                 # "single": Ranz single particle (Eq. 81 / 1970a Eq. 12); "packed": Ranz packed bed (1970a Eq. 13)
             eta_H2=0.0,                        # H2 utilisation at the top used in the overall balance (1970a Section IV); 1967: all H as H2
             fs0=0.0,                           # fractional pre-reduction of the ore at the top (1970b Section V-7)
             fs_target=0.995)                   # mode "estimate": f_s at the tuyere that counts as "fully reduced" [ASSUMED]
    # ---- 7. assumed values ----
    P.update(eps=0.40, phi_ore=1.0, phi_c=1.0, phi_lime=1.0, phi_p=1.0, rho_slag=2800.0, rho_FeO_liq=4500.0, eta_tuyere=0.2)
    note("[ASSUMED]", "bed voidage ε", 0.40, "not given; typical blast furnace 0.35-0.45")
    note("[ASSUMED]", "shape factors φ", 1.0, "not given; spheres")
    note("[ASSUMED]", "slag / molten FeO density (kg/m3)", "2800 / 4500", "needed in Eq. 33, not given")
    note("[ASSUMED]", "η in T_m = (1-η)T_t + η t_c (Eq. 92)", 0.2, "coke-core size (R_c, L_1) not given")
    note("[ASSUMED]", "gas thermal conductivity", "0.0207 (T/273)^0.81 kcal/m hr K", "needed for h_p (Eq. 81), not given")
    note("[ASSUMED]", "steam temperature T_v in Eq. 91", "= T_b", "moisture enters with the blast")
    note("[ASSUMED]", "reverse rates clipped at 0", "max(0, R)", "avoids tiny negative rates near the top")
    note("[ASSUMED]", "R5 off after melting", "-", "shrinking-core H2 reduction is for solid ore")
    note("[ASSUMED]", "melting stage", "t held at 1673 K", "solids absorb the heat of fusion before the R3 zone")
    return add_derived(P)

def add_derived(P):
    """Values calculated from the inputs (so they stay consistent if inputs change)."""
    geo, vol = P["geo"], P["bed_volumes"]; tot = sum(vol.values())
    # top dust is a RESULT: dust ratio (kg dust / kg charge) x charge. The ratio is set once from the preset plant data.
    charge = sum(P.get(k, 0.0) for k in ["W_ore", "W_coke", "W_lime", "W_Mn_ore", "W_metal_Fe", "W_silica"])
    if "dust_ratio" not in P:
        P["dust_ratio"] = P["W_dust"] / charge
    P["W_dust"] = P["dust_ratio"] * charge
    P["N_coke"] = vol["coke"] / tot * (1 - P["eps"]) / (np.pi * P["dc"] ** 3 / 6)        # coke particles / m3 bed
    P["N_lime"] = vol["lime"] / tot * (1 - P["eps"]) / (np.pi * P["dp_lime"] ** 3 / 6)   # limestone particles / m3 bed
    P["rho_c"]  = P["coke_mass_per_charge"] / vol["coke"] / (1 - P["eps"])               # apparent density of coke, kg/m3
    P["Fm_h"]   = P["Fs"] * P["Ch0"]                                                     # kmol Fe2O3 / hr
    P["Qw"]     = (400 * geo["D_belly"] + 1000 * geo["D_hearth"] + 100) * 1e3             # kcal/hr wall loss [PAPER Eq. 106]
    P["Ob"]     = P["W_oil"] / (60 * P["Fb"]) * 1000                                     # g oil per Nm3 blast
    P["Cc0"]    = P["W_coke"] * P["coke"]["C"] / M["C"] / P["Fs"]                        # kmol C (coke) / m3 bed at the top  [1970b Eq. 21]
    P["n_SiO2"] = slag_SiO2(P)                                                           # kmol SiO2/hr going into the slag   [1970a Eq. 3]
    P["solid_mix"] = solid_mixture(P)                                                    # kg/hr of each solid component at the top
    return P

MODELS = ["1967", "1970a", "1970b"]
MODEL_NAMES = {"1967": "Muchi 1967", "1970a": "Yagi & Muchi 1970a (Improved)", "1970b": "Yagi & Muchi 1970b (Estimations)"}
MODES = ["analyse", "estimate"]
MODE_NAMES = {"analyse": "Analyse (charge given)", "estimate": "Estimate (charge found)"}
PAPER_STANDARD_P0 = 2.033e4      # top pressure (abs., kgf/m2) of the standard case of 1970b (Figs. 2, 4, 10) and 1970a Table 2

def model_switches(model):
    """The physics switches of model "1967", "1970a" or "1970b" (nothing else: operating inputs are not touched)."""
    model = str(model)
    if model not in MODELS:
        raise ValueError(f"model must be one of {MODELS}, not {model!r}")
    sw = dict(model=model, wgs_rate=False, silica=False, cs_model="linear", hp_model="single", eta_H2=0.0,
              pressure_in_rates=False, k1_A=347.0, k2_A=2.99e13, k2_E=80000.0)
    if model in ("1970a", "1970b"):                     # "Improved Mathematical Model", Trans. ISIJ 10 (1970) 181
        sw.update(wgs_rate=True, silica=True, cs_model="components", hp_model="single", eta_H2=0.42)
    if model == "1970b":                                # "Theoretical Estimations ...", Trans. ISIJ 10 (1970) 392
        sw.update(pressure_in_rates=True,               # Section II: gas pressure in all gas-solid rates
                  k2_A=1.0e12, k2_E=59000.0,            # standard k2 of Figs. 14-16
                  k1_A=577.6)                           # Eq. 32: k1 = exp(6.3586 - 6877.8/RT)
    return sw

REFERENCE_KEYS = ["W_ore", "W_coke", "W_lime", "W_Mn_ore", "W_metal_Fe", "W_silica", "W_dust", "Fs", "Ch0", "CL0", "rho_b0",
                  "N_ore", "L_fusion", "bed_volumes", "coke_mass_per_charge"]

def reference_charge(P):
    """The charge of P and the bed data that belong to it (mode "estimate" scales from these, see set_charge)."""
    return {k: (dict(P[k]) if isinstance(P[k], dict) else P[k]) for k in REFERENCE_KEYS}

def apply_model(P, model):
    """Copy of P with the physics switches of model "1967", "1970a" or "1970b"."""
    P = dict(P); P.update(model_switches(model))
    P = add_derived(P)
    P["ref"] = reference_charge(P)
    return P


def slag_SiO2(P):
    """SiO2 that goes into the slag, kmol/hr (charge - dust; before any silica reduction)."""
    src = [(P["W_ore"], P["ore"]), (P["W_coke"], P["coke"]), (P["W_Mn_ore"], P["Mn_ore"]), (P["W_lime"], P["lime"]),
           (P["W_silica"], dict(SiO2=1.0))]
    return (sum(W * c.get("SiO2", 0.0) for W, c in src) + pci_oxides(P).get("SiO2", 0.0)
            - P["W_dust"] * P["dust"].get("SiO2", 0.0)) / M["SiO2"]

def solid_mixture(P):
    """kg/hr of each component of the burden at the top (iron oxide as Fe2O3, as in C_h0).   [for 1970a Eqs. 18-38]"""
    src = [(P["W_ore"], P["ore"]), (P["W_coke"], P["coke"]), (P["W_Mn_ore"], P["Mn_ore"]), (P["W_lime"], P["lime"]),
           (P["W_silica"], dict(SiO2=1.0))]
    tot = lambda ox: sum(W * c.get(ox, 0.0) for W, c in src)
    n_lime = P["CL0"] * P["Fs"]                                                    # kmol CaCO3/hr
    return dict(nFe2O3=P["Ch0"] * P["Fs"], Fe=P["W_metal_Fe"], C=P["W_coke"] * P["coke"]["C"],
                SiO2=tot("SiO2"), Al2O3=tot("Al2O3") + tot("TiO2"), MnO=tot("MnO"), MgO=tot("MgO"),
                CaO=max(tot("CaO") - n_lime * M["CaO"], 0.0), nCaCO3=n_lime)

PA, PD = make_parameters("A"), make_parameters("D")

keys = ["Fb", "Tb", "Vb", "W_oil", "P0", "W_coke", "W_ore", "W_lime", "Fs", "dp", "dp_ore", "dc", "rho_b0", "Ch0", "CL0",
        "N_ore", "N_coke", "N_lime", "rho_c", "Fm_h", "L_fusion", "Qw", "Ob", "k2_A", "k2_E", "eps"]

def overall_material_balance(P):
    """Element balances around the whole furnace -> pig iron and top gas.   [PAPER Eqs. 95-100]"""
    o, d, pig = P["ore"], P["dust"], P["pig"]
    blast = 60.0 * P["Fb"]                                                     # Nm3/hr
    # Fe  (Eq. 95)
    Fe_in = P["W_ore"] * o["TFe"] + P["W_Mn_ore"] * P["Mn_ore"]["TFe"] + P["W_metal_Fe"]
    Wp = (Fe_in - P["W_dust"] * d["TFe"]) / pig["Fe"]                          # kg/hr
    # C  (Eq. 96), kmol C/hr that leaves as CO + CO2
    inj = injectants(P)
    C_gas = P["W_coke"] * P["coke"]["C"] / M["C"] + inj["C"] + P["W_lime"] / M["CaCO3"] \
            - P["W_dust"] * d["C"] / M["C"] - Wp * pig["C"] / M["C"]
    # H2 (Eq. 98), kmol/hr  (+ coal H and coal moisture, v6)
    H2_gas = blast * P["Vb"] / 18000.0 + inj["H2"] + inj["H2O"]
    # O2 (Eq. 99), kmol O2/hr
    Fe_FeO = o["FeO"] * M["Fe"] / M["FeO"]                                     # Fe present as FeO
    Fe2O3 = (o["TFe"] - Fe_FeO) * M["Fe2O3"] / (2 * M["Fe"])                   # mass fraction Fe2O3
    O_ore = P["W_ore"] * (Fe2O3 * 3 * M["O"] / M["Fe2O3"] + o["FeO"] * M["O"] / M["FeO"]) / 32.0
    O_ore *= (1.0 - P.get("fs0", 0.0))                                         # pre-reduced ore brings less O (1970b V-7)
    dFe_FeO = d["FeO"] * M["Fe"] / M["FeO"]
    O_dust = P["W_dust"] * ((d["TFe"] - dFe_FeO) * 3 * M["O"] / (2 * M["Fe"]) + d["FeO"] * M["O"] / M["FeO"]) / 32.0
    O2_gas = (O_ore - O_dust
              + Wp * pig["Mn"] / M["Mn"] / 2 + Wp * pig["Si"] / M["Si"]        # MnO -> Mn, SiO2 -> Si
              + (0.21 + P["O2_enrich"]) * blast / NM3 + blast * P["Vb"] / 18000.0 / 2 + P["W_lime"] / M["CaCO3"]
              + inj["O2"] + inj["H2O"] / 2)                                    # coal O and coal moisture (v6)
    # top gas (Eqs. 96-100), Nm3/hr.  eta_H2 = H2O/(H2 + H2O) at the top (1970a Section IV; 1967: 0)
    H2O_top = P.get("eta_H2", 0.0) * H2_gas                                    # kmol/hr
    O2_C = O2_gas - H2O_top / 2.0                                              # O2 that leaves with carbon (CO, CO2)
    xF = 2 * NM3 * (C_gas - O2_C); yF = NM3 * C_gas - xF
    zF = (0.79 - P["O2_enrich"]) * blast + NM3 * inj["N2"]; wF = NM3 * (H2_gas - H2O_top); vF = NM3 * H2O_top
    F0 = xF + yF + zF + wF + vF
    return dict(Wp=Wp, F0=F0, x0=xF / F0, y0=yF / F0, z0=zF / F0, w0=wF / F0, v0=vF / F0, C_gas=C_gas, O2_gas=O2_gas, H2_gas=H2_gas)

def slag_rate(P, Wp):
    """Slag production W_s (kg/hr), condensed-phase balance.   [PAPER Eq. 101]"""
    src = [(P["W_ore"], P["ore"]), (P["W_coke"], P["coke"]), (P["W_Mn_ore"], P["Mn_ore"]), (P["W_lime"], P["lime"]),
           (P["W_silica"], dict(SiO2=1.0)), (1.0, pci_oxides(P))]                  # + coal ash (v6)
    tot = lambda ox: sum(W * c.get(ox, 0.0) for W, c in src) - P["W_dust"] * P["dust"].get(ox, 0.0)
    SiO2 = tot("SiO2") - Wp * P["pig"]["Si"] * M["SiO2"] / M["Si"]
    MnO = tot("MnO") - Wp * P["pig"]["Mn"] * M["MnO"] / M["Mn"]
    return tot("CaO") + SiO2 + tot("MgO") + MnO + tot("Al2O3") + tot("TiO2")

def raceway_conditions(P, t_c=1800.0):
    """Gas leaving the tuyere zone = bottom boundary condition of the gas.   [PAPER Eqs. 90-92]

    t_c : temperature of coke entering the raceway (= solids temperature at the tuyere level), K
    """
    blast = 60.0 * P["Fb"]
    # ---- composition by counting atoms (kmol/hr) ----
    O2 = (0.21 + P["O2_enrich"]) * blast / NM3
    N2 = (0.79 - P["O2_enrich"]) * blast / NM3
    H2O = blast * P["Vb"] / 18000.0
    C_oil, H2_oil = P["W_oil"] * P["beta_C_oil"] / M["C"], P["W_oil"] * P["beta_H_oil"] / M["H2"]
    CO, H2 = 2 * O2 + H2O, H2O + H2_oil
    pc = pci_raceway(P)                                                          # v6: coal adds CO, H2, N2 (0 without PCI)
    CO += pc["CO"]; H2 += pc["H2"]; N2 += pc["N2"]
    CO += P.get("hearth_CO", 0.0)          # CO made in the hearth (last FeO, Si, Mn reduced by coke) rises with the bosh gas
    n = CO + H2 + N2
    # ---- theoretical flame temperature, Eq. 91 (coefficients per kmol N2) ----
    Ob, bH, bC, Vb_kg = P["Ob"], P["beta_H_oil"], P["beta_C_oil"], P["Vb"] / 1000.0
    a_ = 7.089e-3 * bH * Ob
    b_ = 1.181e-3 * bC * Ob
    c_ = 1.266 * (0.21 + P["O2_enrich"] - (5.6 * bH + 0.933 * bC) * 1e-3 * Ob)
    d_ = 1.575 * Vb_kg + 14.18 * (bH * Ob) * 1e-3
    A = (0.50 + 1.20 * (b_ + c_) + 1.005 * d_) * 1e-3
    B = 3.25 + 6.60 * (b_ + c_) + 6.61 * d_
    Fp = a_ + b_ + c_
    Tb, Tv, to = P["Tb"], P["Tb"], P["t_oil"]
    E = -115596 * a_ - 52832 * (b_ + c_) + 31382 * d_
    F_ = (6.50 + 8.27 * Fp) * Tb + (0.50 + 0.129 * Fp) * 1e-3 * Tb ** 2 + 1.877e5 * Fp / Tb
    G = (2 * a_ - d_) * (7.16 * Tv + 1.29e-3 * Tv ** 2)
    Hh = (13.24 * a_ + 5.86 * b_) * to + (0.81 * a_ + 2 * b_) * 1e-3 * to ** 2 + (2.2e5 * b_ / to if b_ > 0 else 0.0)
    J1 = 7.19 * a_ + 0.93 * b_ - 2.00 * c_ - 3.13 * d_
    J2 = -1.641 * a_ + 0.929 * b_ - 0.07 * c_ + 1.285 * d_
    J3 = 187.7 * a_ + 407.7 * b_ + 297.7 * c_ + 110 * d_
    J = 298 * J1 + 88.804 * J2 + 3.3557 * J3
    D_ = E - F_ + G - Hh + J
    C_ = (c_ + d_) * (2.93 * t_c + 1.0e-3 * t_c ** 2)
    Tt = (np.sqrt(B ** 2 + A * (C_ - D_)) - B) / A
    if pc["n"] > 0:                                                                          # v6: PCI cools the flame
        n0 = 2 * O2 + H2O + H2O + H2_oil + (0.79 - P["O2_enrich"]) * blast / NM3          # raceway gas without the coal
        h = (n0 * gas_enthalpy_mean(Tt) + pc_heat(P, pc, t_c, Tt)) / (n0 + pc["n"])
        Tt = gas_temperature_mean(h)
    Tm = (1 - P["eta_tuyere"]) * Tt + P["eta_tuyere"] * t_c                                  # Eq. 92
    Tm_raceway = Tm
    if P.get("heat_method", "paper") == "coupled":
        # v5: the bosh gas is the raceway gas MIXED with the hearth CO (made at the hot metal temperature) and minus the
        # heat the dripping liquid takes near the raceway. In v4 both were free: the hearth CO entered at T_m and the
        # heat gained by the liquid was not taken from the gas.
        nh, Th, Qrw = P.get("hearth_CO", 0.0), P.get("hearth_T", Tm), P.get("hearth_Qrw", 0.0)
        n0 = n - nh
        H = n0 * gas_enthalpy_mean(Tm) + nh * gas_enthalpy_mean(Th) - Qrw
        Tm = gas_temperature_mean(H / max(n, 1e-9))
    return dict(F1=NM3 * n, x1=CO / n, w1=H2 / n, z1=N2 / n, Tt=Tt, Tm=Tm, Tm_raceway=Tm_raceway, n_raceway=n)


def pci_raceway(P):
    """Raceway gas added by the coal (v6), kmol/hr: coal C replaces coke C (same CO), coal O and moisture burn or gasify
    extra coke carbon to CO, coal H gives H2, coal N gives N2."""
    i = injectants(P); W = P.get("W_pci", 0.0)
    if W <= 0:
        return dict(CO=0.0, H2=0.0, N2=0.0, n=0.0, W=0.0)
    c = P["pci"]
    CO = 2 * i["O2"] + i["H2O"]
    H2 = W * c.get("H", 0.0) / M["H2"] + i["H2O"]
    return dict(CO=CO, H2=H2, N2=i["N2"], n=CO + H2 + i["N2"], W=W)


def pc_heat(P, pc, t_c, T0):
    """Heat (kcal/hr) that the coal adds to the raceway gas, relative to the same blast without coal, with the gas
    enthalpy counted from 298 K (standard data; v6). Terms: coal C replaces coke C that would have entered hot (t_c);
    coal O burns extra coke C to CO (exothermic); coal moisture + C -> CO + H2 (endothermic); decomposition of the
    coal (endothermic); the ash is heated to the flame temperature (taken at T0)."""
    c, W = P["pci"], pc["W"]
    hC = lambda T: 5.0 * (T - 298.0)                                     # kcal/kmol carbon (mean cp 5 kcal/kmol K) [ASSUMED]
    nC_coal = W * c.get("C", 0.0) / M["C"]; nO = W * c.get("O", 0.0) / 16.0; nW = W * c.get("H2O", 0.0) / 18.0
    q = -nC_coal * hC(t_c)                                               # hot coke carbon no longer needed
    q += nO * (26410.0 + hC(t_c))                                        # C + O -> CO, 110.5 MJ/kmol, coke C enters hot
    q += nW * (-31380.0 + hC(t_c))                                       # H2O + C -> CO + H2, 131.3 MJ/kmol
    q -= W * P.get("dH_pci", 1000.0) / 4.1868                            # decomposition, kJ/kg -> kcal/kg
    q -= W * c.get("ash", 0.0) * 0.25 * (T0 - P.get("t_pci", 353.0))     # ash cp 0.25 kcal/kg K               [ASSUMED]
    q += W * (1 - c.get("ash", 0.0)) * 0.3 * (P.get("t_pci", 353.0) - 298.0)  # coal sensible heat (small)
    return q


def gas_enthalpy_mean(T):
    """kcal/kmol from 298 K for the bosh gas (CO, N2, H2: cp = 6.5 + 1.0e-3 T kcal/kmol K)."""
    return 6.5 * (T - 298.0) + 0.5e-3 * (T ** 2 - 298.0 ** 2)


def gas_temperature_mean(h):
    """Inverse of gas_enthalpy_mean."""
    c = -(h + 6.5 * 298.0 + 0.5e-3 * 298.0 ** 2)
    return (-6.5 + np.sqrt(6.5 ** 2 - 4 * 0.5e-3 * c)) / (2 * 0.5e-3)

def top_solid_temperature(P, T0):
    """Mean temperature t0 (K) of solids at the top of the bed.   [PAPER Eq. 89, Table 6]"""
    return T0 - P["gamma_lambda"] * (T0 - P["T_feed"])

def wall_heat_transfer_coefficient(P, T0, Tm):
    """Overall wall coefficient U, kcal/(m2 hr K).   [PAPER Eqs. 83, 106]"""
    lmtd = (Tm - T0) / np.log((Tm - P["Twe"]) / (T0 - P["Twe"]))
    return P["Qw"] / (wall_area(P["geo"]) * lmtd)

def gas_viscosity(T):
    """Gas viscosity mu, kg/(m hr).   [PAPER Eq. 74]"""
    return 4.960e-3 * T ** 1.5 / (T + 103.0)

def gas_density_normal(x, y, w, v):
    """Gas density at 0 C and 1 atm, kg/Nm3.   [PAPER Eq. 75]"""
    return 1.2507 + 0.7261 * y - 1.1614 * w - 0.4471 * v

def gas_density_actual(rho_N, T, P_atm):
    """Real gas density (kg/m3) at temperature T (K) and pressure P' (atm)."""
    return rho_N * P_atm * 273.0 / T

def gas_specific_heat(T, x, y, w, v):
    """Specific heat of the gas C and dC/dT, kcal/(kg K).   [PAPER Eq. 78]"""
    S1 = 6.50 + 0.60 * x + 4.00 * y + 0.12 * w + 0.66 * v
    S2 = (1.00 + 0.20 * x + 1.40 * y - 0.19 * w + 1.58 * v) * 1e-3
    Mg = 28 + 16 * y - 26 * w - 10 * v                 # mean molar mass of the gas, kg/kmol
    return (S1 + S2 * T - 2.00e5 * y / T ** 2) / Mg, (S2 + 4.00e5 * y / T ** 3) / Mg

def gas_conductivity(T):
    """Gas thermal conductivity, kcal/(m hr K).   [ASSUMED air-like; 0.0438 near 1000 K as in PAPER 3]"""
    return 0.0207 * (T / 273.0) ** 0.81

def D_CO(T, P_atm=1.0):  return (2.592e-6 * T ** 1.78 if T <= 848 else 2.592e-6 * T ** 2.0) / P_atm

def D_CO2(T, P_atm=1.0): return 2.236e-6 * T ** 1.78 / P_atm

def D_H2(T, P_atm=1.0):  return 3.960e-6 * T ** 1.78 / P_atm

def D_H2O(T, P_atm=1.0): return 1.500e-6 * T ** 1.78 / P_atm

def film_mass_transfer(D, d, G, mu, rho):
    """Gas-film coefficient k_f (m/hr): Sh = 2.0 + 0.55 Re^0.5 Sc^(1/3).   [PAPER Eq. 7]"""
    Re, Sc = d * G / mu, mu / (rho * D)
    return D / d * (2.0 + 0.55 * Re ** 0.5 * Sc ** (1 / 3))

def heat_transfer_coefficient(T, G, C, dp, factor=1.0, model="single"):
    """Gas-particle coefficient h_p, kcal/(m2 hr K).
    single: Nu = 2.0 + 0.60 Re^0.5 Pr^(1/3)        [1967 Eq. 81 = 1970a Eq. 12, Ranz, single particle]
    packed: Nu = 2.0 + 0.60 (9 Re)^0.5 Pr^(1/3)    [1970a Eq. 13, Ranz, packed bed: gas 9 times faster between particles]"""
    mu, k = gas_viscosity(T), gas_conductivity(T)
    Re, Pr = dp * G / mu, C * mu / k
    if model == "packed":
        Re = 9.0 * Re
    return factor * k / dp * (2.0 + 0.60 * Re ** 0.5 * Pr ** (1 / 3))

def solid_specific_heat(t, P, comp=None):
    """Solid specific heat C_s and dC_s/dt, kcal/(kg K).
    linear:     C_s = a + b t                                     [1967 Eqs. 79 (A), 80 (D)]
    components: mass-weighted C_s of the components               [1970a Eqs. 18-38]; comp = (fs, fl, fc, melted)"""
    if P.get("cs_model", "linear") != "components" or comp is None:
        return P["Cs_a"] + P["Cs_b"] * t, P["Cs_b"]
    fs, fl, fc, melted = comp
    m_ = solid_masses(P, fs, fl, fc); tC = t - 273.15
    if melted:
        pig = m_.pop("Fe", 0.0); coke = m_.pop("C", 0.0); slag = sum(m_.values())
        m_ = dict(pig=pig, slag=slag, C=coke)
    tot = sum(m_.values())
    c0 = sum(v * _cpt(k, tC) for k, v in m_.items()) / tot
    c1 = sum(v * _cpt(k, tC + 1.0) for k, v in m_.items()) / tot
    return c0, c1 - c0                                    # same as before: C_s(t) and (C_s(t + 1) - C_s(t)) / 1 K

def _cp(name, tC):
    """Specific heat of one component, kcal/(kg C); tC in C.   [1970a Eqs. 18-38; outside the given range the nearest formula]"""
    t = max(tC, 100.0)
    if name == "C":     return 0.1716 + 0.344e-3 * t - 0.1633e-6 * t * t if t <= 1000 else 0.2920 + 0.6617e-4 * t     # 18, 19
    if name == "SiO2":  return 0.1663 + 0.1854e-3 * t if t <= 250 else (0.2195 + 0.5244e-4 * t if t <= 600 else 0.2366 + 0.235e-4 * t)  # 20-22
    if name == "Al2O3": return 0.1910 + 0.1278e-3 * t - 0.04799e-6 * t * t                                       # 23
    if name == "MnO":   return 0.1539 + 0.2011e-4 * t                                                             # 24
    if name == "MgO":   return 0.2200 + 0.1104e-3 * t - 0.06781e-6 * t * t if t <= 600 else 0.2448 + 0.0300e-3 * t  # 25, 26
    if name == "CaCO3": return 0.1941 + 0.1428e-3 * t - 0.06883e-6 * t * t                                       # 27
    if name == "CaO":   return 0.1845 + 0.0530e-3 * t if t <= 400 else 0.1980 + 0.0200e-3 * t                    # 28, 29
    if name == "FeO":   return 0.1692 + 0.1978e-4 * t                                                             # 30
    if name == "Fe3O4": return 0.1507 + 0.1278e-3 * t - 0.05536e-6 * t * t                                       # 31
    if name == "Fe2O3": return 0.1520 + 0.0950e-3 * t if t <= 300 else 0.1636 + 0.0620e-3 * t                    # 32, 33
    if name == "Fe":    return 0.1073 + 0.06115e-3 * t if t <= 768 else (0.1700 if t <= 906 else 0.1504 + 22.25 / t)  # 34-36
    if name == "pig":   return 0.203                                                                               # 37
    if name == "slag":  return 0.4083 - 0.08600e-3 * min(max(t, 1400.0), 1700.0)                                   # 38
    raise KeyError(name)

_CP_TABLE = {}


def _cpt(name, tC):
    """_cp from a 1 C table with linear interpolation (v5: faster; equal to _cp except within 1 C of a jump between two of the paper's formulas)."""
    tab = _CP_TABLE.get(name)
    if tab is None:
        tab = _CP_TABLE[name] = [_cp(name, float(k)) for k in range(0, 3602)]
    if tC <= 0.0: return tab[0]
    if tC >= 3600.0: return tab[3600]
    i = int(tC); w = tC - i
    return tab[i] + w * (tab[i + 1] - tab[i])


def solid_masses(P, fs, fl, fc):
    """kg/hr of each solid component at reduction degree fs, limestone decomposition fl and coke conversion fc."""
    s = P["solid_mix"]; n = s["nFe2O3"]
    fs = min(max(fs, 0.0), 1.0)
    if fs < 0.111:   a = fs / 0.111;           iron = dict(Fe2O3=n * (1 - a) * M["Fe2O3"], Fe3O4=2 / 3 * n * a * 231.54)
    elif fs < 0.333: a = (fs - 0.111) / 0.222; iron = dict(Fe3O4=2 / 3 * n * (1 - a) * 231.54, FeO=2 * n * a * M["FeO"])
    else:            a = (fs - 0.333) / 0.667; iron = dict(FeO=2 * n * (1 - a) * M["FeO"], Fe=2 * n * a * M["Fe"])
    iron["Fe"] = iron.get("Fe", 0.0) + s["Fe"]
    fl = min(max(fl, 0.0), 1.0)
    return dict(iron, C=s["C"] * (1 - min(max(fc, 0.0), 1.0)), SiO2=s["SiO2"], Al2O3=s["Al2O3"], MnO=s["MnO"], MgO=s["MgO"],
                CaO=s["CaO"] + s["nCaCO3"] * fl * M["CaO"], CaCO3=s["nCaCO3"] * (1 - fl) * M["CaCO3"])

def mixture_cp(t, P, fs, fl, fc, melted):
    """Mass-weighted mean specific heat of the solids (or of the molten materials + coke), kcal/(kg K)."""
    m_ = solid_masses(P, fs, fl, fc); tC = t - 273.15
    if melted:                                  # molten zone: Fe -> pig iron, oxides -> slag, coke stays coke
        pig = m_.pop("Fe", 0.0); coke = m_.pop("C", 0.0); slag = sum(m_.values())
        return (pig * _cp("pig", tC) + slag * _cp("slag", tC) + coke * _cp("C", tC)) / (pig + slag + coke)
    return sum(v * _cp(k, tC) for k, v in m_.items()) / sum(m_.values())

def reduction_stage(fs):
    """0: Fe2O3->Fe3O4, 1: Fe3O4->FeO, 2: FeO->Fe."""
    return 0 if fs < 0.111 else (1 if fs < 0.333 else 2)

def K1(t, fs):
    """(CO2/CO) at equilibrium for the current reduction stage.   [PAPER Eqs. 14-18]"""
    if fs < 0.111:   return np.exp(4.91 + 6235.0 / t)        # Eqs. 14, 16
    if t <= 848.0:   return np.exp(-0.7625 + 543.3 / t)      # Eq. 15
    if fs < 0.333:   return np.exp(2.13 - 2050.0 / t)        # Eq. 17
    return np.exp(-2.642 + 2164.0 / t)

def K4(t):  return 10 ** (7.0099 - 8202.5 / t)

def K5(t):  return np.exp(8.883 - 8475.0 / t) if t < 848 else np.exp(1.0837 - 1737.2 / t)

def K7(T):  return np.exp(4355.0 / T - 3.8207)

DH1 = {0: -7.88e3, 1: 7.12e3, 2: -5.45e3}

DH5 = {0: -2.8e3, 1: 16.1e3, 2: 6.5e3}

DH2, DH3, DH4, DH6 = 40.8e3, 31.13e3, 42.5e3, 31.5e3

def concentration(t, P_atm):
    """kmol/m3 of gas per unit mole fraction: 273 P'/(22.4 t). 1967 model: P' = 1."""
    return 273.0 * P_atm / (NM3 * t)

def shrinking_core_resistances(d, f, kf, Ds, k_surface):
    """The three resistances (hr/m) of the unreacted shrinking core model.   [PAPER Eqs. 3-6]"""
    a = (1.0 - f) ** (1.0 / 3.0)                       # r_i / r_0
    return 1.0 / kf, (d / 2.0) * (1.0 - a) / (a * Ds), 1.0 / (a ** 2 * k_surface)

def shrinking_core_rate(d, f, dC, kf, Ds, k_surface):
    """Rate for ONE particle (kmol/hr) = pi d^2 dC / (sum of the three resistances)."""
    if f >= 1.0:
        return 0.0
    return np.pi * d ** 2 * dC / sum(shrinking_core_resistances(d, f, kf, Ds, k_surface))

def coke_particle_rate(d, k, Ds, C_gas, kf, rho_c):
    """Rate for ONE coke particle (kmol/hr): film + pore diffusion with reaction.   [PAPER Eqs. 21-28]"""
    m = (d / 2.0) * np.sqrt(rho_c * k / Ds)                            # Thiele modulus, Eq. 27
    Ef = 3.0 * (m / np.tanh(m) - 1.0) / m ** 2 if m > 1e-6 else 1.0   # effectiveness factor, Eq. 26
    return np.pi * d ** 2 * C_gas / (1.0 / kf + 6.0 / (d * Ef * rho_c * k))

def rate_R1(t, fs, x, y, P_r, kf, P, N=None, d=None, eps_p=None):
    """Indirect reduction of iron ore by CO, kmol CO/(m3 bed hr).   [PAPER Eqs. 1-18]"""
    d = P["dp_ore"] if d is None else d
    eps_p = P["eps_p_ore"] if eps_p is None else eps_p
    eps_v = 0.53 + 0.47 * eps_p                       # porosity of the reduced iron layer   Eq. 10
    xi = 0.04 + 0.238 * eps_p                         # labyrinth factor (uses the ORE porosity)  Eq. 11
    Ds = D_CO(t, P_r) * eps_v * xi                    # effective diffusivity in iron layer  Eq. 9
    k1 = P.get("k1_A", 347.0) * np.exp(-3460.0 / t)  # m/hr                                  Eq. 13 (1970b Eq. 32)
    K = K1(t, fs)
    x_eq = (x + y) / (1.0 + K)                        # equilibrium CO fraction
    dC = (x - x_eq) * concentration(t, P_r)
    N = P["N_ore"] if N is None else N
    return max(0.0, N / P["phi_ore"] * shrinking_core_rate(d, fs, dC, kf, Ds, k1 * (1 + 1 / K)))

def rate_R2(t, y, P_r, kf, P):
    """Solution-loss C + CO2 = 2CO, kmol CO2/(m3 bed hr).   [PAPER Eqs. 19-28]"""
    k2 = P["k2_A"] * np.exp(-P["k2_E"] / (R_CAL * t))      # Eq. 25 (default)
    if P.get("kinetics", "paper") == "high_E":            # v5 option: steeper coke reactivity, same rate at T_MATCH
        k2 = P["k2_A"] * np.exp(-P["k2_E"] / (R_CAL * T_MATCH)) * np.exp(-K2_E_HIGH / R_CAL * (1.0 / t - 1.0 / T_MATCH))
    Ds = D_CO2(t, P_r) * P["eps_c"] * (0.04 + 0.238 * P["eps_c"])   # Eq. 28
    return P["N_coke"] / P["phi_c"] * coke_particle_rate(P["dc"], k2, Ds, max(y, 0.0) * concentration(t, P_r), kf, P["rho_c"])

def rate_R3(t, fs, Ws, P):
    """Direct reduction of molten FeO by coke, kmol CO/(m3 bed hr).   [PAPER Eqs. 29-35]"""
    if fs >= 1.0:
        return 0.0
    k3 = 4.66e4 * np.exp(-53300.0 / (R_CAL * t))                       # Eq. 32
    a_eff = 0.078 * 6.0 * (1 - P["eps"]) / (P["phi_c"] * P["dc"])     # Eq. 35, wetted coke area m2/m3
    n_FeO = 3.0 * P["Fm_h"] * (1.0 - fs)                              # kmol FeO/hr still to reduce
    C_FeO = n_FeO / (Ws / P["rho_slag"] + M["FeO"] * n_FeO / P["rho_FeO_liq"])   # Eq. 33
    return k3 * a_eff * C_FeO ** 2

def rate_R4(t, fl, y, P_r, kf, P, N=None, d=None, eps_p=None):
    """Decomposition of limestone CaCO3 = CaO + CO2, kmol CO2/(m3 bed hr).   [PAPER Eqs. 36-46]"""
    d = P["dp_lime"] if d is None else d
    eps_p = P["eps_p_lime"] if eps_p is None else eps_p
    eps_vL = 0.298 + 0.702 * eps_p                    # porosity of the CaO layer   Eq. 43
    Ds = D_CO2(t, P_r) * eps_vL * eps_vL ** 0.41      # Eqs. 42, 44
    k4 = 5.47e6 * np.exp(-40000.0 / (R_CAL * t))      # kmol CO2/(m2 hr)            Eq. 45
    K = K4(t)
    dC = (K - y * P_r) / (R_ATM * t)                  # equilibrium minus bulk CO2 concentration
    N = P["N_lime"] if N is None else N
    return max(0.0, N / P["phi_lime"] * shrinking_core_rate(d, fl, dC, kf, Ds, k4 * R_ATM * t / K))

def rate_R5(t, fs, w, v, P_r, kf, P):
    """Indirect reduction of iron ore by H2, kmol H2/(m3 bed hr).   [PAPER Eqs. 47-54]"""
    eps_v = 0.53 + 0.47 * P["eps_p_ore"]
    Ds = D_H2(t, P_r) * eps_v * (0.04 + 0.238 * P["eps_p_ore"])                         # Eqs. 50 and 11
    k5 = 102.78 * t * np.exp(-14900 / (R_CAL * t)) if t < 848 else 82.50 * t * np.exp(-15300 / (R_CAL * t))   # Eqs. 51, 53
    K = K5(t)
    dC = (w - (w + v) / (1.0 + K)) * concentration(t, P_r)
    return max(0.0, P["N_ore"] / P["phi_ore"] * shrinking_core_rate(P["dp_ore"], fs, dC, kf, Ds, k5 * (1 + 1 / K)))

def rate_R6(t, v, P_r, kf, P):
    """Coke + steam C + H2O = CO + H2, kmol H2O/(m3 bed hr).   [PAPER Eqs. 55-61]"""
    k6 = 4.83e4 * t * np.exp(-17311.0 / t)                                   # Eq. 61
    Ds = D_H2O(t, P_r) * P["eps_c"] * (0.04 + 0.238 * P["eps_c"])           # Eqs. 59-60
    return P["N_coke"] / P["phi_c"] * coke_particle_rate(P["dc"], k6, Ds, max(v, 0.0) * concentration(t, P_r), kf, P["rho_c"])

def rate_R7(T, x, y, w, v, P_atm, eps):
    """Water gas shift CO + H2O = CO2 + H2 (net forward), kmol H2O/(m3 bed hr).   [1970a Eqs. 6-8 = 1970b Eq. 14]
    Graven & Long (1954) quartz-vessel rates; eps = bed voidage (the gas volume). Uses the real pressure P' (atm)."""
    x, y, w, v = max(x, 0.0), max(y, 0.0), max(w, 0.0), max(v, 0.0)
    PT = P_atm / T
    fwd = 7.295e11 * np.exp(-67300.0 / (R_CAL * T)) * np.sqrt(x) * v * PT ** 1.5 * eps / np.sqrt(1.0 + 14.158 * w * PT)
    bwd = 1.386e10 * np.exp(-57000.0 / (R_CAL * T)) * y * np.sqrt(w) * PT ** 1.5 * eps / (1.0 + 4.247 * x * PT)
    return fwd - bwd

def rate_R8(t, fsi, Ws, P):
    """Reduction of silica in slag by coke SiO2(l) + 2C = Si + 2CO, kmol SiO2/(m3 bed hr).   [1970a Eqs. 1-4]
    1st order in the SiO2 concentration of the slag; same wetted coke area beta as R3 (1967 Eq. 35)."""
    k8 = 7.59e4 * np.exp(-62870.0 / (R_CAL * t))                       # m/hr, Eq. 4
    a_eff = 0.078 * 6.0 * (1 - P["eps"]) / (P["phi_c"] * P["dc"])     # m2/m3 bed
    C_SiO2 = P["n_SiO2"] * (1.0 - min(max(fsi, 0.0), 1.0)) / (Ws / P["rho_slag"])   # kmol/m3 slag
    return k8 * a_eff * C_SiO2

DH7, DH8 = -9.84e3, 157.8e3   # kcal per kmol CO2 (1967 Section III-2) and per kmol Si (1967 Eq. 104)

STATE = ["T", "t", "fs", "fl", "x", "y", "rhob", "P", "w", "fc", "fsi"]

def gas_algebraic(T, x, y, ctx, P, w_state=None):
    """Gas flow F (Nm3/hr), H2 fraction w and H2O fraction v.   [1967 Eqs. 64, 76, 77; 1970b Eqs. 28, 29]
    model 1967: w from the water-gas-shift equilibrium; 1970a, 1970b: w is a state (rate R7) and v = phi_H/F - w."""
    F = ((0.79 - P["O2_enrich"]) * 60.0 * P["Fb"] + ctx["phi_H"]) / max(1.0 - x - y, 1e-6)
    if P.get("wgs_rate") and w_state is not None:
        w = min(max(w_state, 0.0), ctx["phi_H"] / F)
        return F, w, ctx["phi_H"] / F - w
    K = K7(T)
    w = K * x * ctx["phi_H"] / (F * (K * x + max(y, 0.0)) + 1e-12)
    return F, w, max(ctx["phi_H"] / F - w, 0.0)

def compute_rates(z, s, melted, ctx, P):
    """Steps 1+2 of a slice: properties, then the six rates, all from the SAME state s."""
    T, t, fs, fl, x, y, rhob, Pk, ws, fc, fsi = s
    P_atm = Pk / P_ATM                                        # real pressure (gas density, Ergun)
    P_r = P_atm if P["pressure_in_rates"] else 1.0            # pressure inside the rates (1967: 1 atm)
    F, w, v = gas_algebraic(T, x, y, ctx, P, ws)
    A = area(z, P["geo"])
    rho_N = gas_density_normal(x, y, w, v)
    G = rho_N * F / A                                         # gas mass velocity, kg/(m2 hr)
    mu, rho = gas_viscosity(T), gas_density_actual(rho_N, T, P_atm)
    kf = lambda D, d: film_mass_transfer(D, d, G, mu, rho)    # Eq. 7 for any gas / particle
    r = dict(R1=0.0, R3=0.0, R5=0.0)
    if not melted:                                            # solid ore: indirect reduction
        r["R1"] = rate_R1(t, fs, x, y, P_r, kf(D_CO(T, P_r), P["dp_ore"]), P)
        r["R5"] = rate_R5(t, fs, w, v, P_r, kf(D_H2(T, P_r), P["dp_ore"]), P)
    else:                                                     # molten FeO: direct reduction
        r["R3"] = rate_R3(t, fs, ctx["Ws"], P)
    r["R2"] = rate_R2(t, y, P_r, kf(D_CO2(T, P_r), P["dc"]), P)
    r["R4"] = rate_R4(t, fl, y, P_r, kf(D_CO2(T, P_r), P["dp_lime"]), P)
    r["R6"] = rate_R6(t, v, P_r, kf(D_H2O(T, P_r), P["dc"]), P)
    r["R7"] = rate_R7(T, x, y, w, v, P_atm, P["eps"]) if P.get("wgs_rate") else 0.0
    r["R8"] = rate_R8(t, fsi, ctx["Ws"], P) if (P.get("silica") and melted) else 0.0
    return r, dict(F=F, w=w, v=v, A=A, rho_N=rho_N, G=G, mu=mu, rho=rho)

def pressure_slope(z, s, ctx, P):
    """dp/dz only (Ergun, Eq. 74): what the pressure sweep needs, without the rates (v5, faster)."""
    T, t, fs, fl, x, y, rhob, Pk, ws, fc, fsi = s
    _xflow(z, ctx, P)
    F, w, v = gas_algebraic(T, x, y, ctx, P, ws)
    rho_N = gas_density_normal(x, y, w, v); G = rho_N * F / area(z, P["geo"])
    mu, rho = gas_viscosity(T), gas_density_actual(rho_N, T, Pk / P_ATM)
    Re = P["dp"] * G / mu
    Jk = 1.75 + 150.0 * (1 - P["eps"]) / Re
    return Jk * (1 - P["eps"]) * G ** 2 / (GC * P["eps"] ** 3 * P["dp"] * rho)


def _xflow(z, ctx, P):
    """v8 (2-D Yagi gas flow): set the gas carrier of this ring at height z and return the lateral inflow terms.
    P["_xf"] holds arrays on the grid Z: c (carrier relative to the tuyere level, from the 2-D pressure field), Lin (gas
    entering from the neighbour rings, Nm3/hr per m) and the donor gas Td, xd, yd, wd. Returns None without cross-flow."""
    xf = P.get("_xf")
    if xf is None:
        return None
    fn = xf.get("_fn")
    if fn is None:
        fn = xf["_fn"] = {k: _f(xf["Z"], xf[k]) for k in ("c", "Lin", "Td", "xd", "yd", "wd")}
    c = fn["c"](z)
    P["Fb"] = xf["Fb0"] * c
    ctx["phi_H"] = ctx.get("_phiH0", ctx["phi_H"]) * c
    return fn


def balance_equations(z, s, melted, ctx, P, extra=False, gas_only=False):
    """Step 3 of a slice: the eleven slopes d(state)/dz.   [1967 Eqs. 66-74; 1970b Eqs. 17-26 add R7, R8, f_c, w]
    gas_only: the gas sweep needs only dT, dx, dy, dw, so the solid specific heat is not evaluated (v5, faster)."""
    T, t, fs, fl, x, y, rhob, Pk, ws, fc, fsi = s
    xfn = _xflow(z, ctx, P)
    r, a = compute_rates(z, s, melted, ctx, P)
    A, F, w = a["A"], a["F"], a["w"]
    C, dCdT = gas_specific_heat(T, x, y, w, a["v"])
    hp = heat_transfer_coefficient(T, a["G"], C, P["dp"], P["hp_factor"], P.get("hp_model", "single"))
    q3 = 6.0 * (1 - P["eps"]) * hp * (T - t) / (P["phi_p"] * P["dp"])            # gas -> solid heat
    if melted:  Ri, zeta, xi, tau, dHi = r["R3"], -1.0, 1.0, 0.0, DH3              # paper's switches
    else:       Ri, zeta, xi, tau, dHi = r["R1"], 1.0, 0.0, 1.0, DH1[reduction_stage(fs)]
    R2, R4, R5, R6, R7, R8 = r["R2"], r["R4"], r["R5"], r["R6"], r["R7"], r["R8"]
    q2 = (1.2507 * xi + 0.7261 * tau) * Ri + 0.5246 * R2 + 1.9768 * R4 + 0.7143 * R5 + 0.5364 * R6 + 2.5014 * R8
    q4 = -dHi * Ri - DH2 * R2 - DH4 * R4 - DH5[reduction_stage(fs)] * R5 - DH6 * R6 - DH7 * R7 - DH8 * R8
    q5 = (16 + 12 * xi) * Ri + 12 * R2 + 44 * R4 + 16 * R5 + 12 * R6 + 56 * R8
    Cs, dCs = (1.0, 0.0) if gas_only else solid_specific_heat(t, P, (fs, fl, fc, melted))
    fg = P.get("rxn_heat_gas", 0.0)                                                # v6.3 option: heat released at the ore surface
    q4_all = q4
    q4_surf = (0.0 if melted else -dHi * Ri) - DH5[reduction_stage(fs)] * R5 - DH7 * R7  # ore reduction by CO, H2 and the shift
    q4g = fg * q4_surf                  # coke reactions (solution loss, Si, Mn, melt-in) stay with the solid, as in the paper
    q4 = q4 - q4g
    fw = P.get("wall_loss_solid", 0.0)
    qw = np.pi * diameter(z, P["geo"]) * ctx["U"] * (T - P["Twe"])                 # wall loss per metre (paper: from the gas)
    q4 = q4 - fw * qw / A                                                            # v6.3: part taken from the burden
    dT = (A * (22.4 * C * q2 * T + q3 - q4g) + (1.0 - fw) * qw) \
         / (a["rho_N"] * F * (C + T * dCdT))                                                       # Eq. 66 (1970b 17)
    t_slope = t - 273.15 if P.get("cs_model") == "components" else t      # 1970a: C_s(t) is a mean value from 0 C, t in C
    dt = A * (q3 + Cs * t * q5 + q4) / (rhob * P["Fs"] * (Cs + t_slope * dCs))                     # Eq. 67 (18)
    dfs = A * (Ri + R5) / (3.0 * P["Fs"] * P["Ch0"])                                               # Eq. 68 (19)
    dfl = A * R4 / (P["Fs"] * P["CL0"])                                                            # Eq. 69 (20)
    dx = 22.4 * A * ((zeta + xi * x) * Ri + (x - 2) * R2 + x * R4 + (x - 1) * R6 + R7 + (2 * x - 2) * R8) / F   # Eq. 70 (22)
    dy = 22.4 * A * ((xi * y - tau) * Ri + (y + 1) * R2 + (y - 1) * R4 + y * R6 - R7 + 2 * y * R8) / F        # Eq. 71 (23)
    dw = 22.4 * A * (w * xi * Ri + w * R2 + w * R4 + R5 + (w - 1) * R6 - R7 + 2 * w * R8) / F                 # Eq. 72 (24)
    if xfn is not None:                         # v8: gas coming in from the neighbour rings mixes in (z points down)
        L = xfn["Lin"](z)
        if L > 0.0:
            dT -= L * (xfn["Td"](z) - T) / F; dx -= L * (xfn["xd"](z) - x) / F
            dy -= L * (xfn["yd"](z) - y) / F; dw -= L * (xfn["wd"](z) - w) / F
    drhob = -A * q5 / P["Fs"]                                                                      # Eq. 73 (25)
    Re = P["dp"] * a["G"] / a["mu"]
    Jk = 1.75 + 150.0 * (1 - P["eps"]) / Re                                                        # Ergun
    dP = Jk * (1 - P["eps"]) * a["G"] ** 2 / (GC * P["eps"] ** 3 * P["dp"] * a["rho"])              # Eq. 74 (26)
    dfc = A * (xi * Ri + R2 + R6 + 2 * R8) / (P["Fs"] * P["Cc0"])                                  # 1970b Eq. 21
    dfsi = A * R8 / P["n_SiO2"]                                                                    # silica reduced in the slag
    out = [dT, dt, dfs, dfl, dx, dy, drhob, dP, dw, dfc, dfsi]
    return (out, dict(r, **a, hp=hp, q3=q3, q4=q4_all, q4g=q4g, Re=Re, Jk=Jk, Cs=Cs)) if extra else out

def _f(Z, arr):
    """Fast linear interpolation on the uniform grid Z (same result as np.interp, without the per-call overhead)."""
    z0 = float(Z[0]); n = len(Z) - 1; dz = (float(Z[-1]) - z0) / n; a = [float(v) for v in arr]
    def f(z):
        u = (z - z0) / dz
        if u <= 0.0: return a[0]
        if u >= n: return a[n]
        i = int(u); w = u - i
        return a[i] + w * (a[i + 1] - a[i])
    return f

def solids_sweep(P, Z, prof, ctx, t0):
    """Solids from the top down with the gas fixed: solid ore -> melting -> molten zone.
    Solid state: t, fs, fl, rhob, fc, fsi (fc = coke conversion, fsi = silica reduced in the slag)."""
    H = P["geo"]["H"]
    gT, gx, gy, gP, gw = (_f(Z, prof[k]) for k in ["T", "x", "y", "P", "w"])
    state = lambda z, t, fs, fl, rb, fc, fsi: [gT(z), t, fs, fl, gx(z), gy(z), rb, gP(z), gw(z), fc, fsi]
    pick = lambda d: [d[1], d[2], d[3], d[6], d[9], d[10]]

    def f_solid(z, s, melted):
        return pick(balance_equations(z, state(z, *s), melted, ctx, P))

    def f_melting(z, s):                     # t fixed; heat that would raise t goes into melting
        t, fs, fl, rb, fc, fsi, m = s
        d = balance_equations(z, state(z, P["t_melt"], fs, fl, rb, fc, fsi), True, ctx, P)
        Cs, dCs = solid_specific_heat(P["t_melt"], P, (fs, fl, fc, True))
        t_slope = P["t_melt"] - 273.15 if P.get("cs_model") == "components" else P["t_melt"]
        heat = d[1] * rb * P["Fs"] * (Cs + t_slope * dCs)
        return [0.0] + pick(d)[1:] + [max(heat, 0.0) / P["L_fusion"]]

    ev_melt = lambda z, s, *a: s[0] - P["t_melt"]; ev_melt.terminal = True; ev_melt.direction = 1
    ev_done = lambda z, s, *a: s[6] - 1.0;        ev_done.terminal = True; ev_done.direction = 1
    opt = dict(method="LSODA", max_step=0.25, rtol=1e-4, atol=1e-7, dense_output=True)
    s1 = solve_ivp(f_solid, [0, H], [t0, P.get("fs0", 0.0), 0.0, P["rho_b0"], 0.0, 0.0], args=(False,), events=ev_melt, **opt)
    if s1.status != 1:
        return s1.sol(Z), H + 1.0, H + 1.0, 0.0
    z1 = s1.t[-1]
    s2 = solve_ivp(f_melting, [z1, H], list(s1.y[:, -1]) + [0.0], events=ev_done, **opt)
    z2 = s2.t[-1] if s2.status == 1 else H + 1.0
    s3 = solve_ivp(f_solid, [z2, H], s2.y[:6, -1], args=(True,), **opt) if (s2.status == 1 and z2 < H) else None
    cols = [s1.sol(z) if z < z1 else (s2.sol(min(z, s2.t[-1]))[:6] if (z < z2 or s3 is None) else s3.sol(z)) for z in Z]
    m_end = 1.0 if s3 is not None else float(min(s2.y[6, -1], 1.0))     # fraction melted at the tuyere
    return np.array(cols).T, z1, z2, m_end

SOLID_KEYS = ["t", "fs", "fl", "rhob", "fc", "fsi"]

def gas_keys(P):
    return ["T", "x", "y", "w"] if P.get("wgs_rate") else ["T", "x", "y"]

def gas_sweep(P, Z, prof, ctx, z_melt, bottom):
    """Gas from the tuyere up (z = H -> 0) with the solids fixed. bottom = (T, x, y[, w]) at the tuyere."""
    st, sfs, sfl, srb, sP, sfc, sfsi, sw = (_f(Z, prof[k]) for k in ["t", "fs", "fl", "rhob", "P", "fc", "fsi", "w"])
    rate = P.get("wgs_rate")
    def f_gas(z, g):
        w = g[3] if rate else sw(z)
        s = [g[0], st(z), min(sfs(z), 1.0), min(sfl(z), 1.0), g[1], max(g[2], 0.0), srb(z), sP(z), w, sfc(z), sfsi(z)]
        d = balance_equations(z, s, z >= z_melt, ctx, P, gas_only=True)
        return [d[0], d[4], d[5], d[8]] if rate else [d[0], d[4], d[5]]
    return solve_ivp(f_gas, [P["geo"]["H"], 0.0], list(bottom), method="LSODA", max_step=0.25,
                     rtol=1e-4, atol=1e-7, dense_output=True).sol(Z)

def pressure_sweep(P, Z, prof, ctx, z_melt):
    """Pressure from the top down with the Ergun equation (Eq. 74)."""
    f = {k: _f(Z, prof[k]) for k in ["T", "t", "fs", "fl", "x", "y", "rhob", "w", "fc", "fsi"]}
    def dP(z, p):
        s = [f["T"](z), f["t"](z), f["fs"](z), f["fl"](z), f["x"](z), max(f["y"](z), 0), f["rhob"](z), p[0], f["w"](z),
             f["fc"](z), f["fsi"](z)]
        return [pressure_slope(z, s, ctx, P)]
    return solve_ivp(dP, [0, P["geo"]["H"]], [P["P0"]], t_eval=Z, max_step=0.5).y[0]

def update_w(P, Z, prof, ctx):
    """Model 1967: w is not a state; keep the equilibrium value in the profile (for the sweeps and plots)."""
    return np.array([gas_algebraic(T, x, y, ctx, P)[1] for T, x, y in zip(prof["T"], prof["x"], prof["y"])])

def solve_furnace(P, init=None, n_grid=201, relax=1.0, drift_tol=0.3, window=30, max_iter=1200, verbose=True, callback=None):
    """Solve the furnace (top -> tuyere) by alternate solids / gas sweeps. Returns profiles + history.

    Stops when the AVERAGE change of the gas temperature profile over the last `window` sweeps is < drift_tol (K).
    (A rule based on the change between two single sweeps is not safe: the overall heat level of the furnace drifts
    slowly, so two sweeps can be almost equal while the furnace is still moving.)
    callback(sweep, Z, prof, hist_row) is optional (used by the desktop app for live plots); if it returns False the run stops.
    """
    tic = time.time(); H = P["geo"]["H"]; Z = np.linspace(0, H, n_grid)
    mb = overall_material_balance(P)                       # 4.1
    Ws = slag_rate(P, mb["Wp"])                             # 4.2
    rw = raceway_conditions(P)                              # 4.3 (first guess t_c = 1800 K)
    ctx = dict(phi_H=rw["F1"] * rw["w1"], Ws=Ws, U=wall_heat_transfer_coefficient(P, 572.0, rw["Tm"]))   # 4.5
    xf = P.get("_xf")
    if xf is not None:                                      # v8: the carrier scales from its tuyere-level value
        ctx["_phiH0"] = ctx["phi_H"]
    def reset_carrier():
        if xf is not None:
            P["Fb"] = xf["Fb0"]; ctx["phi_H"] = ctx["_phiH0"]
    if init is None:
        t0 = top_solid_temperature(P, 572.0)
        prof = dict(T=np.linspace(572.0, rw["Tm"], n_grid), x=np.linspace(mb["x0"], rw["x1"], n_grid),
                    y=np.linspace(mb["y0"], 0.0, n_grid), t=np.linspace(t0, 1800.0, n_grid), fs=np.linspace(0, 1, n_grid),
                    fl=np.clip(np.linspace(-0.5, 1.2, n_grid), 0, 1), rhob=np.linspace(P["rho_b0"], 900.0, n_grid),
                    P=np.linspace(P["P0"], P["P0"] + 7000.0, n_grid), w=np.linspace(mb["w0"], rw["w1"], n_grid),
                    fc=np.linspace(0.0, 0.15, n_grid), fsi=np.zeros(n_grid))
    else:
        prof = {k: np.interp(Z, init["Z"] * H / init["Z"][-1], init[k]) for k in STATE if k in init}
        for k, v0 in [("w", rw["w1"]), ("fc", 0.0), ("fsi", 0.0)]:
            prof.setdefault(k, np.full(n_grid, v0))
    if not P.get("wgs_rate"):
        prof["w"] = update_w(P, Z, prof, ctx)
    hist = []; T_hist = []; z1 = z2 = H + 1; m_end = 0.0; change = np.inf; converged = False
    for it in range(max_iter):
        t0 = top_solid_temperature(P, prof["T"][0])                                   # 4.4 follows current T0
        new, z1, z2, m_end = solids_sweep(P, Z, prof, ctx, t0)                         # 1. solids
        for k, row in zip(SOLID_KEYS, new):
            prof[k] = relax * (np.clip(row, 0, 1) if k in ("fs", "fl", "fc", "fsi") else row) + (1 - relax) * prof[k]
        reset_carrier()
        rw = raceway_conditions(P, t_c=min(prof["t"][-1], 2300.0))                    # tuyere with current t_c
        bottom = (rw["Tm"], rw["x1"], 0.0, rw["w1"])[:len(gas_keys(P))]
        g = gas_sweep(P, Z, prof, ctx, z1, bottom)                                     # 2. gas
        change = float(np.max(np.abs(g[0] - prof["T"])))
        for k, row in zip(gas_keys(P), g):
            prof[k] = relax * (np.maximum(row, 0) if k in ("y", "w") else row) + (1 - relax) * prof[k]
        if not P.get("wgs_rate"):
            prof["w"] = update_w(P, Z, prof, ctx)
        if P.get("_P_fixed") is not None:                                              # v8: pressure from the 2-D field
            prof["P"] = np.interp(Z, np.linspace(0, H, len(P["_P_fixed"])), P["_P_fixed"])
        else:
            prof["P"] = pressure_sweep(P, Z, prof, ctx, z1)                            # 3. pressure
        hist.append(dict(sweep=it, change_T=change, T0=prof["T"][0], x0=prof["x"][0], y0=prof["y"][0], z_melt=z1))
        if verbose and it % 100 == 0:
            print(f"  sweep {it:3d}: change {change:7.2f} K | T0 = {prof['T'][0]:6.1f} K, x0 = {prof['x'][0]:.3f}, "
                  f"y0 = {prof['y'][0]:.3f} | melting at {z1:5.2f} m")
        T_hist.append(prof["T"].copy())
        drift = float(np.mean(np.abs(T_hist[-1] - T_hist[-1 - window]))) if it >= window else np.inf
        hist[-1]["drift"] = drift
        if callback is not None and callback(it, Z, prof, hist[-1]) is False:
            break
        if drift < drift_tol and it >= 2 * window:                                     # 4. converged?
            converged = True
            break
    else:
        converged = False
    stopped = (not converged) and len(hist) < max_iter
    reset_carrier()
    res = dict(Z=Z, **prof, mode="analyse", stopped=stopped, z_melt=z1, z_melt_end=z2, melted_fraction=m_end, ctx=ctx, mb=mb, rw=rw, Ws=Ws, P_used=P,
               history=pd.DataFrame(hist), converged=converged, seconds=time.time() - tic)
    if verbose:
        print(f"  {'converged' if res['converged'] else 'NOT converged'} after {len(hist)} sweeps ({res['seconds']:.0f} s)")
    return add_profiles(P, res)

def add_profiles(P, res):
    """After solving: rates, gas flow, H2, H2O, h_p ... at every height (for plots and checks)."""
    keys = ["R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "F", "w", "v", "rho_N", "hp", "G", "rho", "q4", "q4g", "Re", "Cs"]
    out = {k: [] for k in keys}
    for i, z in enumerate(res["Z"]):
        _, ex = balance_equations(z, [res[k][i] for k in STATE], z >= res["z_melt"], res["ctx"], P, extra=True)
        for k in keys:
            out[k].append(ex[k])
    res.update({k: np.array(v) for k, v in out.items()})
    res["u_gas"] = res["G"] / res["rho"] / 3600.0          # superficial gas velocity, m/s
    xf = P.get("_xf")
    if xf is not None:                                       # v8: back to the tuyere-level carrier; drop the closures
        P["Fb"] = xf["Fb0"]; res["ctx"]["phi_H"] = res["ctx"].get("_phiH0", res["ctx"]["phi_H"]); xf.pop("_fn", None)
    return res

def production(res):
    """Pig iron rate, carbon ratio, silicon in pig iron and H2 utilisation of one result."""
    P = res["P_used"]; Wp = res["mb"]["Wp"]
    C_in = P["W_coke"] * P["coke"]["C"] + injectants(P)["C"] * M["C"]                         # kg C/hr charged + injected
    Si_pig = res["fsi"][-1] * P["n_SiO2"] * M["Si"] / Wp * 100 if P.get("silica") else float("nan")
    return {"pig iron rate W_p (t/hr)": Wp / 1e3, "carbon ratio C_r (kg C/t pig)": C_in / (Wp / 1e3),
            "coke rate (kg/t pig)": P["W_coke"] / (Wp / 1e3),
            "PCI rate (kg/t pig)": P.get("W_pci", 0.0) / (Wp / 1e3),
            "H2 utilisation at the top v0/(w0+v0)": res["v"][0] / max(res["w"][0] + res["v"][0], 1e-12),
            "coke conversion in the zone f_c": res["fc"][-1],
            "silica reduced in the slag f_Si": res["fsi"][-1] if P.get("silica") else float("nan"),
            "Si from silica reduction (wt % of pig)": Si_pig}

def summary(res):
    P = res["P_used"]; i = min(np.searchsorted(res["Z"], res["z_melt"]), len(res["Z"]) - 1)
    out = {"model": MODEL_NAMES[P.get("model", "1967")], "mode": MODE_NAMES[res.get("mode", "analyse")],
           "top gas temperature T0 (K)": res["T"][0], "top solid temperature t0 (K)": res["t"][0],
           "top CO x0": res["x"][0], "top CO2 y0": res["y"][0], "top H2 w0": res["w"][0], "top H2O v0": res["v"][0],
           "top gas flow F0 (Nm3/hr)": res["F"][0],
           "CO utilisation y0/(x0+y0)": res["y"][0] / (res["x"][0] + res["y"][0]),
           "melting starts at z (m)": res["z_melt"], "f_s when melting starts": res["fs"][i],
           "f_s at the tuyere": res["fs"][-1],
           "limestone 98 % done at z (m)": res["Z"][np.argmax(res["fl"] > 0.98)],
           "gas temperature at tuyere (K)": res["T"][-1], "solid temperature at tuyere (K)": res["t"][-1],
           "pressure drop top->tuyere (kgf/m2)": res["P"][-1] - res["P"][0]}
    out.update(production(res))
    out["sweeps"] = len(res["history"])
    return out

def integrate(res, values):
    """Integral over the height of (values x area), using the trapezoid rule."""
    A = np.array([area(z, res["P_used"]["geo"]) for z in res["Z"]])
    return np.trapezoid(A * values, res["Z"])

def conservation_checks(res):
    P = res["P_used"]; Z = res["Z"]
    # ---- carbon, kmol C / hr
    C_top = (res["x"][0] + res["y"][0]) * res["F"][0] / NM3
    C_bottom = (res["x"][-1] + res["y"][-1]) * res["F"][-1] / NM3
    C_added = integrate(res, res["R2"] + res["R3"] + res["R4"] + res["R6"] + 2 * res["R8"])
    # ---- energy, kcal / hr  (enthalpy written as C*T, as in the paper)
    Cg = np.array([gas_specific_heat(T, x, y, w, v)[0] for T, x, y, w, v in zip(res["T"], res["x"], res["y"], res["w"], res["v"])])
    Hg = res["rho_N"] * res["F"] * Cg * res["T"]
    if P.get("cs_model") == "components":         # 1970a: C_s is a mean value from 0 C -> enthalpy C_s (t - 273) + mass lost at C_s t
        Hs = res["rhob"] * P["Fs"] * res["Cs"] * (res["t"] - 273.15)
        Hs = Hs - np.concatenate([[0.0], np.cumsum(273.15 * 0.5 * (res["Cs"][1:] + res["Cs"][:-1]) * -np.diff(res["rhob"] * P["Fs"]))])
    else:
        Hs = res["rhob"] * P["Fs"] * res["Cs"] * res["t"]
    D = np.array([diameter(z, P["geo"]) for z in Z])
    wall = np.trapezoid(np.pi * D * res["ctx"]["U"] * (res["T"] - P["Twe"]), Z)
    react = integrate(res, res["q4"])
    react_g = integrate(res, res["q4g"]) if "q4g" in res else 0.0
    melt = P["L_fusion"] * res["melted_fraction"]
    fw = P.get("wall_loss_solid", 0.0)              # v6.3: part of the wall loss taken from the burden
    gas_side = Hg[-1] - Hg[0] - (1.0 - fw) * wall + react_g      # v6.3: part of the reaction heat released into the gas
    solid_side = Hs[-1] - Hs[0] - (react - react_g) + melt + fw * wall
    return {"C in top gas (kmol/hr)": C_top, "C at tuyere + C added by R2,R3,R4,R6,R8": C_bottom + C_added,
            "carbon error, zone (%)": 100 * (C_top - C_bottom - C_added) / C_top,
            "C in top gas from overall balance 4.1": res["mb"]["C_gas"],
            "carbon error vs overall balance (%)": 100 * (C_top / res["mb"]["C_gas"] - 1),
            "heat given by gas to solids (gas side, kcal/hr)": gas_side,
            "heat taken by solids (solid side, kcal/hr)": solid_side,
            "energy error (% of gas heat at tuyere)": 100 * (gas_side - solid_side) / Hg[-1]}


# ============================================================================ mode "estimate": charge rates as results
def set_charge(P, ore_scale, W_coke):
    """Copy of P with the ore-bearing charge (ore, sinter, limestone, Mn ore, metallic Fe, silica, dust) times ore_scale and
    the coke rate W_coke (kg/hr). The bed data that depend on the charge (F_s, C_h0, C_L0, rho_b0, N_ore, heat of fusion,
    bed volumes) are scaled from the reference values of the paper's operation, so ore_scale = 1 with the reference coke
    rate gives back the paper's inputs exactly."""
    ref = P["ref"]; Q = dict(P); c = W_coke / ref["W_coke"]; s = ore_scale
    for k in ["W_ore", "W_lime", "W_Mn_ore", "W_metal_Fe", "W_silica", "W_dust"]:
        Q[k] = ref[k] * s
    Q["W_coke"] = W_coke
    vol = {k: v * (c if k == "coke" else s) for k, v in ref["bed_volumes"].items()}
    Q["bed_volumes"] = vol
    Q["coke_mass_per_charge"] = ref["coke_mass_per_charge"] * c
    Q["Fs"] = ref["Fs"] * sum(vol.values()) / sum(ref["bed_volumes"].values())
    Q["Ch0"] = ref["Ch0"] * ref["Fs"] * s / Q["Fs"]
    Q["CL0"] = ref["CL0"] * ref["Fs"] * s / Q["Fs"]
    mass_ref = sum(ref[k] for k in ["W_ore", "W_coke", "W_lime", "W_Mn_ore", "W_metal_Fe", "W_silica"])
    mass = sum(Q[k] for k in ["W_ore", "W_coke", "W_lime", "W_Mn_ore", "W_metal_Fe", "W_silica"])
    Q["rho_b0"] = ref["rho_b0"] * ref["Fs"] / mass_ref * mass / Q["Fs"]
    ore_frac = lambda v: (v["sinter"] + v["ore"]) / sum(v.values())
    Q["N_ore"] = ref["N_ore"] * ore_frac(vol) / ore_frac(ref["bed_volumes"])
    Q["L_fusion"] = ref["L_fusion"] * s
    return add_derived(Q)

def carbon_needed(res):
    """Coke rate (kg/hr) that closes the carbon balance of a result:
    coke C = C burnt at the tuyeres + C gasified in the zone (R2, R3, R6, 2 R8) + C dissolved in pig iron + C in the dust."""
    P = res["P_used"]; blast = 60.0 * P["Fb"]
    O2 = (0.21 + P["O2_enrich"]) * blast / NM3; H2O = blast * P["Vb"] / 18000.0
    i = injectants(P)
    C_raceway = 2 * O2 + H2O + 2 * i["O2"] + i["H2O"] - i["C"]                        # kmol C/hr from coke at the tuyeres
    C_zone = integrate(res, res["R2"] + res["R3"] + res["R6"] + 2 * res["R8"])
    C_pig = res["mb"]["Wp"] * P["pig"]["C"] / M["C"]; C_dust = P["W_dust"] * P["dust"]["C"] / M["C"]
    C_hearth = P.get("hearth_CO", 0.0)                                                # C used by the hearth reactions
    return (C_raceway + C_zone + C_pig + C_dust + C_hearth) * M["C"] / P["coke"]["C"]

def reduction_residual(res, fs_target=0.995):
    """fs_target - f_s at the tuyere: > 0 too much ore (not reduced enough), < 0 room for more ore."""
    return fs_target - res["fs"][-1]

def solve_productivity(P, ore_scale=1.0, W_coke=None, fs_target=None, tol_fs=1e-3, tol_C=1e-2, max_outer=20, verbose=True,
                       callback=None, init=None, residual=None, search="bracket", slope0=0.4, **solver):
    """Mode "estimate" (Yagi & Muchi 1970b, Section IV): find the ore and coke charge rates of a steady operation.
    Works with every model ("1967", "1970a", "1970b").
    Conditions at the tuyere:
      * the ore is reduced: f_s(tuyere) = fs_target. The paper asks for f_s = 1, but the molten-FeO rate R3 is of 2nd order in
        FeO, so f_s only creeps towards 1; a whole range of ore rates gives 0.999. 0.995 is used as "fully reduced". [ASSUMED]
      * the carbon balance is closed: coke C = C burnt at the tuyeres + C gasified in the zone + C in pig iron + C in dust.
    The limestone, Mn ore, metallic Fe and dust stay in the same ratio to the ore as in the paper's operation. [ASSUMED]
    Each outer step solves the furnace (warm start from the previous step), then updates the coke rate from the carbon
    balance (damped) and the ore rate by regula falsi (Illinois) on the reduction residual once the answer is bracketed.
    Returns the last result; res["outer"] is the table of the steps.
    callback(it, Z, prof, row) is called after every sweep (as in solve_furnace) and with it = -1 after every outer step
    (then prof = the result, row = the step); if it returns False the search stops."""
    tic = time.time(); W_coke = P["ref"]["W_coke"] if W_coke is None else W_coke
    fs_target = P.get("fs_target", 0.995) if fs_target is None else fs_target
    solver.setdefault("verbose", False)
    rows, res = [], init                              # init: a result to warm-start the first solve (optional)
    lo = hi = None                                    # (scale, residual) with residual < 0 and > 0
    for k in range(max_outer):
        Q = set_charge(P, ore_scale, W_coke)
        res = solve_furnace(Q, init=res, callback=callback, **solver)
        g = residual(res) if residual is not None else reduction_residual(res, fs_target)   # > 0: too much ore
        Wc_new = carbon_needed(res)
        rows.append(dict(step=k, ore_scale=ore_scale, W_ore=Q["W_ore"], W_coke=W_coke, W_coke_needed=Wc_new, residual=g,
                         fs_tuyere=res["fs"][-1], Wp=res["mb"]["Wp"], T0=res["T"][0], sweeps=len(res["history"])))
        if verbose:
            print(f"  step {k}: ore x{ore_scale:.4f} ({Q['W_ore']/1e3:.1f} t/hr), coke {W_coke/1e3:.2f} t/hr (needs "
                  f"{Wc_new/1e3:.2f}) | residual {g:+.4f} | f_s(tuyere) = {res['fs'][-1]:.4f} | W_p = {res['mb']['Wp']/1e3:.1f} t/hr, T0 = {res['T'][0]:.1f} K")
        if abs(g) < tol_fs and abs(Wc_new / W_coke - 1) < tol_C:
            break
        if res.get("stopped") or (callback is not None and callback(-1, res["Z"], res, rows[-1]) is False):
            res["stopped"] = True
            break
        # ---- ore. search="secant": secant on the last two steps only (for a residual that drifts while the search runs,
        # e.g. the coupled hearth, whose feedback is updated every step; old bracket ends would be out of date)
        if search == "secant":
            slope = slope0
            if len(rows) >= 2 and abs(rows[-2]["ore_scale"] - ore_scale) > 1e-6:
                slope = (g - rows[-2]["residual"]) / (ore_scale - rows[-2]["ore_scale"])
                slope = min(max(slope, 0.2 * slope0), 10.0 * slope0)
            new_scale = ore_scale - g / slope
            new_scale = min(max(new_scale, 0.92 * ore_scale), 1.08 * ore_scale)
            W_coke = (W_coke + 0.7 * (Wc_new - W_coke)) * (0.4 + 0.6 * new_scale / ore_scale)
            ore_scale = new_scale
            continue
        # ---- ore: bracket, then Illinois regula falsi; before bracketing, a step from the typical slope d(residual)/d(scale)
        if g > 0:
            hi = (ore_scale, g) if hi is None or ore_scale < hi[0] else hi
        else:
            lo = (ore_scale, g) if lo is None or ore_scale > lo[0] else lo
        if lo is not None and hi is not None:
            new_scale = lo[0] - lo[1] * (hi[0] - lo[0]) / (hi[1] - lo[1])
            if len(rows) >= 2 and np.sign(rows[-2]["residual"]) == np.sign(g):        # Illinois: halve the old end
                if g > 0: lo = (lo[0], lo[1] / 2)
                else:     hi = (hi[0], hi[1] / 2)
        else:                                         # not bracketed yet: secant slope from the last two steps (else 0.4)
            slope = 0.4
            if len(rows) >= 2 and abs(rows[-2]["ore_scale"] - ore_scale) > 1e-6:
                slope = (g - rows[-2]["residual"]) / (ore_scale - rows[-2]["ore_scale"])
                slope = min(max(slope, 0.02), 2.0)    # the residual grows with the ore; keep the slope sensible
            new_scale = ore_scale - g / slope
            new_scale = min(max(new_scale, 0.85 * ore_scale), 1.15 * ore_scale)
        # ---- coke: damped fixed point on the carbon balance, scaled with the change of ore
        W_coke = (W_coke + 0.7 * (Wc_new - W_coke)) * (0.4 + 0.6 * new_scale / ore_scale)
        ore_scale = new_scale
    res["outer"] = pd.DataFrame(rows); res["mode"] = "estimate"
    last = rows[-1]
    res["outer_converged"] = abs(last["residual"]) < tol_fs and abs(last["W_coke_needed"] / last["W_coke"] - 1) < tol_C
    res["fs_target"] = fs_target
    res["seconds_total"] = time.time() - tic
    if verbose:
        print(f"  charge rates {'found' if res['outer_converged'] else 'NOT converged'} after {len(rows)} steps "
              f"({res['seconds_total']:.0f} s)")
    return res


# ============================================================================ one entry point for both modes
def solve(P, mode="analyse", **kw):
    """mode "analyse": solve_furnace (charge given); mode "estimate": solve_productivity (charge found)."""
    if mode == "analyse":
        kw.pop("ore_scale", None); kw.pop("W_coke", None); kw.pop("fs_target", None)
        return solve_furnace(P, **kw)
    if mode == "estimate":
        return solve_productivity(P, **kw)
    raise ValueError(f"mode must be one of {MODES}, not {mode!r}")


# ============================================================================ burden composition along the height
FE_FRACTION = {"Fe2O3": 2 * M["Fe"] / M["Fe2O3"], "Fe3O4": 3 * M["Fe"] / 231.54, "FeO": M["Fe"] / M["FeO"], "Fe": 1.0}

def burden_composition(res):
    """Iron-bearing burden along the height: mass % Fe2O3, Fe3O4, FeO, Fe (of the iron-bearing part) and its Fe content.
    From f_s with the stages of the model: Fe2O3 -> Fe3O4 (f_s 0 -> 0.111), -> FeO (-> 0.333), -> Fe (-> 1).
    The stages follow each other (real ore has several layers at once); the total f_s and the Fe content are exact."""
    P = res["P_used"]; rows = {k: [] for k in ["Fe2O3", "Fe3O4", "FeO", "Fe", "Fe_content"]}
    for fs in res["fs"]:
        ms = solid_masses(P, fs, 0.0, 0.0); ms["Fe"] = ms.get("Fe", 0.0) - P["solid_mix"]["Fe"]   # without the scrap Fe
        tot = sum(ms.get(k, 0.0) for k in FE_FRACTION)
        for k in FE_FRACTION:
            rows[k].append(100 * ms.get(k, 0.0) / tot)
        rows["Fe_content"].append(100 * sum(ms.get(k, 0.0) * f for k, f in FE_FRACTION.items()) / tot)
    return {k: np.array(v) for k, v in rows.items()}


BURDEN_PHASES = ["Fe2O3", "Fe3O4", "FeO", "Fe"]

def burden_amounts(res):
    """t/hr of Fe2O3, Fe3O4, FeO and metallic Fe (from the ore; scrap Fe not counted) moving down at each height, from f_s.
    Valid down to the start of melting (below it the iron is liquid)."""
    P = res["P_used"]; out = {k: [] for k in BURDEN_PHASES}
    for fs in res["fs"]:
        ms = solid_masses(P, fs, 0.0, 0.0); ms["Fe"] = ms.get("Fe", 0.0) - P["solid_mix"]["Fe"]
        for k in BURDEN_PHASES:
            out[k].append(ms.get(k, 0.0) / 1e3)
    return {k: np.array(v) for k, v in out.items()}

def pellet_layers(fs):
    """Picture of one ore particle at reduction degree fs, as fractions of its radius r0.
    phases: (name, inner radius, outer radius) from the centre out, Fe2O3 core -> Fe3O4 -> FeO -> Fe shell, each layer holding
    its share of the iron atoms (particle size kept constant).  core: the unreacted-core radius used in the rate equation
    R1, r_i/r0 = (1 - f_s)^(1/3)   [PAPER Eqs. 3-6]."""
    fs = min(max(fs, 0.0), 1.0)
    if fs < 0.111:   a = fs / 0.111;           fe = dict(Fe2O3=1 - a, Fe3O4=a)
    elif fs < 0.333: a = (fs - 0.111) / 0.222; fe = dict(Fe3O4=1 - a, FeO=a)
    else:            a = (fs - 0.333) / 0.667; fe = dict(FeO=1 - a, Fe=a)
    layers, cum = [], 0.0
    for k in BURDEN_PHASES:
        share = fe.get(k, 0.0)
        if share > 1e-9:
            layers.append((k, cum ** (1 / 3), (cum + share) ** (1 / 3)))
        cum += share
    return dict(phases=layers, core=(1.0 - fs) ** (1 / 3))

# ---------------------------------------------------------------------------- measured data, for validation
MEASURED_NAMES = {"z": "z", "depth": "z", "fs": "fs", "f_s": "fs", "reduction": "fs",
                  "fe2o3": "Fe2O3", "fe3o4": "Fe3O4", "feo": "FeO", "fe": "Fe", "fe_metal": "Fe",
                  "t_solid": "t", "t_gas": "T", "co": "x", "x": "x", "co2": "y", "y": "y"}
MEASURED_HELP = ("CSV with a column z (m below the stock line) and any of: fs (reduction degree 0-1); Fe2O3, Fe3O4, FeO, Fe "
                 "(mass % of the iron-bearing burden); t_solid, t_gas (K); CO, CO2 (mole fraction). Lines starting with # are skipped.")

def read_measured(path):
    """Read measured data (furnace dissection, probe samples) from a CSV file -> DataFrame with standard column names."""
    df = pd.read_csv(path, comment="#")
    df.columns = [MEASURED_NAMES.get(str(c).strip().lower().replace(" ", "_").replace("(m)", "").strip("_"), None) or str(c).strip()
                  for c in df.columns]
    if "z" not in df.columns:
        raise ValueError("The file needs a column 'z' (m below the stock line). " + MEASURED_HELP)
    keep = ["z"] + [c for c in ["fs", "Fe2O3", "Fe3O4", "FeO", "Fe", "t", "T", "x", "y"] if c in df.columns]
    if len(keep) == 1:
        raise ValueError("No known data column found. " + MEASURED_HELP)
    return df[keep].apply(pd.to_numeric, errors="coerce").dropna(subset=["z"]).sort_values("z").reset_index(drop=True)

def model_at(res, z, quantity):
    """Model value of a quantity at depths z (linear interpolation)."""
    src = burden_composition(res) if quantity in BURDEN_PHASES else res
    return np.interp(np.asarray(z, float), res["Z"], np.asarray(src[quantity], float))

def compare_measured(res, meas):
    """Model against measured points: number of points, mean error (model - measured), RMSE and largest error per quantity.
    Burden phases and fs are compared only above the start of melting."""
    rows = []
    units = dict(fs="-", Fe2O3="mass %", Fe3O4="mass %", FeO="mass %", Fe="mass %", t="K", T="K", x="-", y="-")
    for q in [c for c in meas.columns if c != "z"]:
        d = meas[["z", q]].dropna()
        if q in BURDEN_PHASES or q == "fs":
            d = d[d["z"] <= res["z_melt"]]
        if d.empty:
            continue
        err = model_at(res, d["z"], q) - d[q].to_numpy(float)
        rows.append({"quantity": q, "unit": units[q], "points": len(d), "mean error (model - measured)": err.mean(),
                     "RMSE": float(np.sqrt(np.mean(err ** 2))), "largest |error|": float(np.abs(err).max())})
    return pd.DataFrame(rows)
