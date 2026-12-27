"""Cases (all inputs of one run), field definitions for the Setup tabs, the material library, checks and export.

No window code here, so everything can be tested without Qt.
A case is a plain dictionary that can be saved as JSON:
    {"name", "preset", "geometry": {8 dimensions}, "inputs": {all model inputs}, "material_source": {material: library entry},
     "solver": {grid, tolerance, ...}}
"""
import copy, json, os, math
import numpy as np
import pandas as pd
import bfmodel as m

APP_VERSION = "9.0"

# ----------------------------------------------------------------------------- field definitions
# (key, label, unit shown, scale = shown / stored, decimals, min, max, step, tooltip)
GEOMETRY_FIELDS = {
    "Heights (top → bottom)": [
        ("L_throat", "Straight throat", "m", 1, 2, 0.0, 6.0, 0.05, "Straight (vertical) part just below the stock line. 0 = none."),
        ("L_shaft", "Stock line → top of belly", "m", 1, 2, 8.0, 30.0, 0.05, "Includes the straight throat."),
        ("L_belly", "Belly", "m", 1, 2, 0.5, 6.0, 0.05, ""),
        ("L_bosh", "Bosh", "m", 1, 2, 1.0, 6.0, 0.05, ""),
        ("L_below_bosh", "Bosh → tuyere level", "m", 1, 2, 0.0, 3.0, 0.05, "From the bottom of the bosh down to the tuyeres."),
    ],
    "Diameters": [
        ("D_throat", "Throat", "m", 1, 2, 3.0, 15.0, 0.05, ""),
        ("D_belly", "Belly", "m", 1, 2, 4.0, 18.0, 0.05, ""),
        ("D_hearth", "Hearth", "m", 1, 2, 3.0, 17.0, 0.05, "Diameter at the tuyere level."),
    ],
}

OPERATION_FIELDS = {
    "Blast": [
        ("Fb", "Blast volume (dry)", "Nm³/min", 1, 0, 500, 9000, 10, "Dry blast volume blown into the tuyeres."),
        ("Tb", "Blast temperature", "K", 1, 0, 700, 1700, 5, "Hot blast temperature (1366 K = 1093 °C)."),
        ("Vb", "Blast humidity", "g/Nm³", 1, 1, 0, 80, 0.5, "Moisture in the blast."),
        ("O2_enrich", "Oxygen enrichment", "%-points", 100, 2, 0, 10, 0.1, "Extra O₂ in the blast, in percentage points above 21 % (0 in the paper)."),
    ],
    "Injection": [
        ("t_oil", "Oil temperature", "K", 1, 0, 280, 500, 5, "Temperature of the injected oil (oil rate and analysis are in Raw Material)."),
    ],
    "Top": [
        ("P0", "Top pressure (absolute)", "kgf/cm²", 1e-4, 3, 1.0, 5.0, 0.01, "Absolute gas pressure at the stock line."),
    ],
    "Tuyeres (v6)": [
        ("n_tuyeres", "Number of tuyeres", "", 1, 0, 4, 60, 1, "Not given in the papers (assumed 24 for B.F. A and D). Used for the tuyere velocity, kinetic energy and raceway depth."),
        ("d_tuyere", "Tuyere diameter (inner)", "mm", 1000, 0, 60, 300, 5, "Not given in the papers (assumed 170 mm)."),
    ],
    "Pulverised coal injection (v6)": [
        ("W_pci", "Coal rate", "t/hr", 1e-3, 2, 0, 120, 0.5, "Pulverised coal through the tuyeres (0 = no PCI, as in the papers). Coal C replaces coke C at the tuyeres."),
        ("pci.C", "Coal C", "%", 100, 1, 0, 100, 0.5, "Coal analysis, mass % (typical values)."),
        ("pci.H", "Coal H", "%", 100, 2, 0, 20, 0.1, ""),
        ("pci.O", "Coal O", "%", 100, 2, 0, 30, 0.1, ""),
        ("pci.N", "Coal N", "%", 100, 2, 0, 5, 0.1, ""),
        ("pci.ash", "Coal ash", "%", 100, 2, 0, 30, 0.1, "Ash goes to the slag (analysis assumed: 50 % SiO₂, 32 % Al₂O₃, …)."),
        ("pci.H2O", "Coal moisture", "%", 100, 2, 0, 15, 0.1, ""),
        ("dH_pci", "Decomposition heat", "kJ/kg", 1, 0, 0, 3000, 50, "Heat to break the coal into C, H₂, O, N. Typical about 1000 kJ/kg; it varies with the coal [ASSUMED]."),
    ],
}

# v7: the few inputs of the simple view (everything else is in the expert view)
SIMPLE_FIELDS = {
    "Charge": [
        ("W_ore", "Ore + sinter", "t/hr", 1e-3, 1, 0, 2000, 1, "Ore-bearing charge. In Estimate mode it is a result (only the start of the search)."),
        ("W_coke", "Coke", "t/hr", 1e-3, 2, 0, 600, 0.5, "Coke charge. In Estimate mode it is a result (only the start of the search)."),
        ("W_oil", "Oil through the tuyeres", "t/hr", 1e-3, 2, 0, 100, 0.5, "Heavy oil injected at the tuyeres (as in the papers)."),
        ("W_pci", "Coal through the tuyeres (PCI)", "t/hr", 1e-3, 1, 0, 120, 0.5, "Pulverised coal (0 in the papers)."),
    ],
    "Blast": [f for f in OPERATION_FIELDS["Blast"]],
}

HEARTH_FIELDS = {
    "Hearth (liquid pool below the tuyeres)": [
        ("hearth_depth", "Hearth depth (tuyeres → bottom)", "m", 1, 2, 0.5, 8.0, 0.1, "Drawn to scale. The pool is well mixed, so the depth does not change the result."),
        ("liquid_level", "Liquid level above the bottom", "m", 1, 2, 0.1, 6.0, 0.1, "Drawn to scale only."),
        ("Q_hearth", "Hearth heat loss (walls + bottom)", "10⁶ kcal/hr", 1e-6, 2, 0.0, 30.0, 0.1,
         "Heat lost through the hearth. More loss → colder hot metal and less Si. Assumed 2.0 × 10⁶ kcal/hr."),
    ],
}

HEAT_METHODS = {"Coupled (v5, recommended): hearth pool coupled to the bosh gas": "coupled",
                "Paper (v4): hearth pool heat balance": "paper",
                "Rist (v4): heat balance of the lower zone (Rist diagram)": "rist"}
HEAT_METHOD_SHORT = {"coupled": "coupled (v5)", "paper": "paper (v4)", "rist": "Rist (v4)"}
KINETICS = {"Paper (as the chemistry chosen)": "paper",
            "Later onset (v5 option, E = 90 kcal/mol)": "high_E"}
KINETICS_HELP = ("Solution loss C + CO₂ → 2CO. 'Paper' uses k₂ of the chosen chemistry. 'Later onset' keeps the same rate at "
                 "1500 K but with a higher activation energy (90 kcal/mol), so the reaction starts only near 1150–1200 K, "
                 "as in later coke-reactivity studies. It is an assumption for comparison, not from the papers.")
RIST_FIELDS = [
    ("T_R", "Rist: reserve zone temperature T_R", "K", 1, 0, 1000, 1400, 10,
     "Top of the lower (elaboration) zone; Rist uses about 1000 °C (1273 K). The wustite point W is taken at this temperature."),
    ("rist_wall_share", "Rist: share of wall loss below T_R", "%", 100, 0, 0, 100, 5,
     "Part of the shaft wall heat loss that belongs to the lower zone."),
    ("T_hm_target", "Estimate: hot metal temperature target", "K", 1, 0, 1600, 1900, 5,
     "Estimate mode (coupled or Rist method): the ore rate is found so that the hot metal leaves at this temperature."),
]

DUST_FIELD = ("dust_ratio", "Top dust (calculated from)", "kg per t charge", 1e3, 2, 0.0, 60.0, 0.1,
              "Dust blown out with the top gas, per tonne of charge (ore + coke + limestone + Mn ore + scrap). "
              "The dust rate is calculated from this; 13.4 kg/t gives the 4.2 t/hr of B.F. (A).")

DIST_FIELDS = {
    "Burden distribution along the radius (2-D only)": [
        ("n_rings", "Number of rings (centre → wall)", "–", 1, 0, 2, 16, 1, "2-D rings only. Equal-area rings. More rings = finer radial detail, longer run (each ring is one column)."),
        ("n_cols", "Grid columns, Yagi (centre → wall)", "–", 1, 0, 4, 48, 1,
         "2-D grid (Yagi 1982) only. Columns of equal width (v9 default 32). The time grows about with columns × rows."),
        ("grid_rows", "Grid rows, Yagi (stock line → tuyeres)", "–", 1, 0, 51, 501, 10,
         "2-D grid (Yagi 1982) only. Rows of the mesh (v9 default 301). The 1-D and ring steps use the solver's height points."),
        ("yagi_start_rings", "Rings of step 2 (before the Yagi grid)", "–", 1, 0, 2, 16, 1,
         "v9: the grid run is solved in three steps, 1-D → rings → Yagi grid. More rings give a better start, but take longer."),
        ("oc_strength", "Strength of the ore/coke profile", "%", 100, 0, 0, 60, 5, "How much the ore share of the centre and wall rings differs from the mean."),
        ("wall_layer", "Wall heat loss fades over", "m", 1, 2, 0.1, 4.0, 0.1,
         "v6.2: the wall heat loss per m² fades exponentially with the distance from the wall over this length (at the "
         "belly), so it changes smoothly from ring to ring and does not depend on the number of rings."),
        ("t_soften", "Softening starts at (top of cohesive zone)", "K", 1, 0, 1073, 1673, 10,
         "Solid temperature where the ore starts to soften. The cohesive zone is drawn from here down to the end of melting."),
        ("dm_radius", "Yagi grid: dead zone radius at the tuyeres", "r/R", 1, 2, 0.0, 0.8, 0.05,
         "Dead zone (deadman) of coke at the bottom centre that the solids do not pass (Yagi 1982, Fig. 8a). 0 = none."),
        ("dm_height", "Yagi grid: dead zone height above the tuyeres", "m", 1, 1, 0.0, 8.0, 0.1,
         "Height of the dead zone cone above the tuyere level."),
        ("layer_scale", "Yagi grid: ore + coke layer thickness × charge", "–", 1, 1, 0.5, 4.0, 0.1,
         "1 = one charge makes one ore and one coke layer (about 1.1 m together for B.F. A). Larger values give thicker "
         "layers (as if several charges were dumped together) and a clearer zig-zag gas flow."),
        ("eps_ore", "Yagi grid: voidage of ore layers (gas flow)", "–", 1, 2, 0.2, 0.6, 0.01,
         "Voidage of the ore layers for the gas resistance only (Yagi 1982, Table 2: 0.36). The reactions keep the mixed-bed voidage."),
        ("eps_coke", "Yagi grid: voidage of coke layers (gas flow)", "–", 1, 2, 0.2, 0.7, 0.01,
         "Voidage of the coke layers for the gas resistance only (Yagi 1982, Table 2: 0.45)."),
        ("cz_voidage", "Yagi grid: voidage of softened ore layers", "–", 1, 2, 0.02, 0.36, 0.01,
         "Only for the 2-D grid (Yagi 1982). From the softening temperature the ore layers close gradually, down to this "
         "value when melting starts (Yagi 1982, Table 2: 0.10); the gas then goes sideways through the open coke layers."),
    ],
}
GAS_FLOWS = {"Same pressure drop, gas straight up (v7)": "split",
             "2-D gas flow, also sideways (Yagi 1982, v8)": "yagi"}
OC_PROFILES = {"Uniform": "uniform", "More coke in the centre": "centre coke", "More coke at the wall": "wall coke",
               "From the charging program (v6)": "charging"}
DIM_LABELS = {"1D": "1-D (height)", "2D": "2-D rings (height × radius)", "2DY": "2-D grid, Yagi 1982"}

PARAMETER_FIELDS = {
    "Burden in the bed": [
        ("Fs", "Solid volume flow F_s", "m³ bed/hr", 1, 1, 10, 1000, 1, "Volume of bed that moves down per hour (Table 2)."),
        ("rho_b0", "Bulk density at the top ρ_b0", "kg/m³ bed", 1, 0, 300, 3000, 5, ""),
        ("Ch0", "Iron oxide at the top C_h0", "kmol Fe₂O₃/m³", 1, 3, 0.1, 20, 0.01, "All Fe counted as Fe₂O₃. Use the button to calculate it from the raw material."),
        ("CL0", "Limestone at the top C_L0", "kmol CaCO₃/m³", 1, 4, 0, 5, 0.01, ""),
    ],
    "Particles": [
        ("dp", "Mean burden diameter d_p", "mm", 1e3, 2, 5, 80, 0.1, "Used for heat transfer and the Ergun equation (Eq. 82)."),
        ("dp_ore", "Ore / sinter diameter", "mm", 1e3, 2, 5, 60, 0.1, ""),
        ("N_ore", "Ore particles per m³ bed", "1/m³", 1, 0, 1e3, 1e7, 1000, "Section II-1 of the paper."),
        ("dc", "Coke diameter", "mm", 1e3, 2, 10, 120, 0.5, ""),
        ("dp_lime", "Limestone diameter", "mm", 1e3, 2, 5, 80, 0.5, ""),
        ("eps", "Bed voidage ε", "–", 1, 3, 0.2, 0.6, 0.01, "Assumed 0.40 (not given in the paper)."),
        ("phi_ore", "Shape factor φ, ore", "–", 1, 2, 0.3, 1.0, 0.01, "1 = sphere."),
        ("phi_c", "Shape factor φ, coke", "–", 1, 2, 0.3, 1.0, 0.01, ""),
        ("phi_lime", "Shape factor φ, limestone", "–", 1, 2, 0.3, 1.0, 0.01, ""),
        ("phi_p", "Shape factor φ, burden (heat transfer, Ergun)", "–", 1, 2, 0.3, 1.0, 0.01, ""),
        ("eps_p_ore", "Ore porosity", "–", 1, 3, 0, 0.8, 0.01, ""),
        ("eps_c", "Coke porosity", "–", 1, 3, 0, 0.8, 0.01, ""),
        ("eps_p_lime", "Limestone porosity", "–", 1, 3, 0, 0.8, 0.01, ""),
    ],
    "Bed volumes per charge (Table 1)": [
        ("bed_volumes.sinter", "Sinter", "m³", 1, 3, 0, 100, 0.01, "Used to share the bed between coke and limestone particles."),
        ("bed_volumes.ore", "Ore", "m³", 1, 3, 0, 100, 0.01, ""),
        ("bed_volumes.metal", "Metallic Fe", "m³", 1, 3, 0, 100, 0.01, ""),
        ("bed_volumes.lime", "Limestone", "m³", 1, 3, 0, 100, 0.01, ""),
        ("bed_volumes.Mn_ore", "Mn ore", "m³", 1, 3, 0, 100, 0.01, ""),
        ("bed_volumes.silica", "Silica", "m³", 1, 3, 0, 100, 0.01, ""),
        ("bed_volumes.coke", "Coke", "m³", 1, 3, 0.01, 100, 0.01, ""),
        ("coke_mass_per_charge", "Coke mass per charge", "t", 1e-3, 3, 0.1, 100, 0.01, ""),
    ],
    "Thermal and liquids": [
        ("t_melt", "Melting temperature of the burden", "K", 1, 0, 1300, 1800, 5, "Above this the ore melts and R3 takes over."),
        ("L_fusion", "Heat of fusion (total)", "10⁶ kcal/hr", 1e-6, 2, 0, 100, 0.1, ""),
        ("T_feed", "Temperature of the charge", "K", 1, 0, 250, 400, 1, ""),
        ("Twi", "Cooling water in", "K", 1, 2, 273, 373, 0.5, ""),
        ("Twe", "Cooling water out", "K", 1, 2, 273, 373, 0.5, "Used for the wall heat loss."),
        ("gamma_lambda", "γλ of Eq. 89 (top solid temperature)", "–", 1, 6, 0, 1, 0.001, "Table 6."),
        ("Cs_a", "Solid specific heat a (C_s = a + b t)", "kcal/kg K", 1, 4, 0, 1, 0.001, ""),
        ("Cs_b", "Solid specific heat b", "10⁻⁵ kcal/kg K²", 1e5, 3, 0, 20, 0.01, ""),
        ("rho_slag", "Slag density", "kg/m³", 1, 0, 1500, 4000, 10, "Assumed."),
        ("rho_FeO_liq", "Molten FeO density", "kg/m³", 1, 0, 3000, 6000, 10, "Assumed."),
    ],
}

MODEL_FIELDS = {
    "Model settings": [
        ("hp_factor", "Heat transfer factor (× h_p)", "–", 1, 2, 0.1, 5, 0.1, "Multiplies the gas–solid heat transfer coefficient of Eq. 81."),
        ("eta_tuyere", "η at the tuyere (Eq. 92)", "–", 1, 2, 0, 0.9, 0.05, "Share of gas that passes through the cooler coke core. Assumed 0.2."),
        ("k1_A", "CO reduction k₁ = A·exp(−3460/t), A", "m/hr", 1, 1, 50, 2000, 1, "1967 Eq. 13: 347. 1970b Eq. 32: 577.6."),
        ("rxn_heat_gas", "Ore-reduction heat given to the gas", "%", 100, 0, 0, 100, 10,
         "0 % = paper (Muchi 1967 Eq. 67): all reaction heat goes to the solid, so in the reserve zone the solid can be a few K "
         "hotter than the gas. Shares the heat of R1, R5 and the shift R7 with the gas. Coke reactions always stay with the solid."),
        ("wall_loss_solid", "Wall heat loss taken from the burden", "%", 100, 0, 0, 100, 10,
         "0 % = paper: the wall cools only the gas. In a real furnace the wall also cools the burden next to it."),
    ],
    "1970 additions (models 1970a and 1970b)": [
        ("eta_H2", "H₂ utilisation at the top η_H₂ (overall balance)", "–", 1, 2, 0, 0.8, 0.01,
         "1970a Section IV: H₂O/(H₂+H₂O) of the top gas, 0.40–0.45 in practice. Used only in the overall material balance."),
        ("fs0", "Pre-reduction of the ore at the top f_s0", "–", 1, 2, 0, 0.95, 0.05, "1970b Section V-7. 0 = no pre-reduction."),
        ("fs_target", "Estimate mode: f_s at the tuyere = 'fully reduced'", "–", 1, 4, 0.95, 0.9999, 0.001,
         "The ore rate is found so that f_s reaches this value at the tuyere. 1 cannot be reached exactly (R3 is 2nd order)."),
    ],
}

MODEL_LABELS = {"1967": "Muchi 1967", "1970a": "Yagi & Muchi 1970a (Improved)", "1970b": "Yagi & Muchi 1970b (Estimations)"}
MODEL_HELP = {
    "1967": "The original physics: reactions R1–R6, water gas shift at equilibrium, C_s a straight line, 1 atm in the rates.",
    "1970a": "1967 + water gas shift as a rate (R7), silica reduction (R8), H₂ utilisation, h_p choice, C_s per component.",
    "1970b": "1970a + gas pressure in the rates and the 1970b rate constants (k₁ = 577.6, k₂ with 59 kcal/mol).",
}
MODE_LABELS = {"analyse": "Analyse (charge given)", "estimate": "Estimate (charge found)"}
MODE_HELP = {
    "analyse": "The charge rates in Raw Material are inputs. The model shows what happens inside the furnace "
               "(profiles, where the ore melts, how far it is reduced at the tuyere).",
    "estimate": "The ore and coke rates are RESULTS (Yagi & Muchi 1970b, Section IV): the model finds the charge at which the ore "
                "is just reduced at the tuyere and the carbon balance closes, so it predicts the pig iron rate and the carbon ratio. "
                "The charge in Raw Material is only the starting point. Limestone, Mn ore, scrap and dust keep their ratio to the ore.",
}
CS_MODELS = {"per component (1970a Eqs. 18–38)": "components", "straight line a + b t (1967 Eq. 79)": "linear"}
HP_MODELS = {"single particle (Ranz, Eq. 81 / 1970a Eq. 12)": "single", "packed bed (Ranz, 1970a Eq. 13)": "packed"}

SOLVER_FIELDS = [
    ("n_grid", "Grid points along the height", "–", 1, 0, 51, 1001, 50, "201 is enough; 401 changes T₀ by about 3 K."),
    ("drift_tol", "Stop tolerance", "K", 1, 2, 0.01, 10, 0.05, "Stop when the T profile changed less than this (on average) over the last sweeps."),
    ("window", "Sweeps compared", "–", 1, 0, 5, 200, 5, "The profile is compared with the one this many sweeps earlier."),
    ("max_iter", "Maximum sweeps", "–", 1, 0, 50, 10000, 50, ""),
]
SOLVER_DEFAULTS = dict(n_grid=201, drift_tol=0.3, window=30, max_iter=1200, warm_start=True)

K2_MODELS = {"1967 paper (Eq. 25): 2.99×10¹³ exp(−80000/RT)": (2.99e13, 80000.0),
             "1970b (Paper 4): 10¹² exp(−59000/RT)": (1e12, 59000.0)}

# ----------------------------------------------------------------------------- materials
# key in the case, name shown, rate key, rate scale (t/hr shown), analysis components (stored as mass fractions)
MATERIALS = [
    dict(key="ore", name="Ore + sinter", rate="W_ore", comps=["TFe", "FeO", "SiO2", "CaO", "MgO", "MnO", "Al2O3", "TiO2"]),
    dict(key="coke", name="Coke", rate="W_coke", comps=["C", "SiO2", "CaO", "MgO", "MnO"]),
    dict(key="lime", name="Limestone", rate="W_lime", comps=["SiO2", "CaO"]),
    dict(key="Mn_ore", name="Mn ore", rate="W_Mn_ore", comps=["TFe", "SiO2", "CaO", "MgO", "MnO", "Al2O3"]),
    dict(key="metal", name="Metallic Fe (scrap)", rate="W_metal_Fe", comps=None, fixed="100 % Fe"),
    dict(key="silica", name="Silica", rate="W_silica", comps=None, fixed="100 % SiO₂"),
    dict(key="oil", name="Heavy oil (tuyere)", rate="W_oil", comps=["C", "H"]),
]
OUTPUTS = [
    dict(key="pig", name="Pig iron", rate=None, comps=["C", "Fe", "Mn", "Si"]),
    dict(key="dust", name="Top dust", rate=None, comps=["TFe", "FeO", "C", "SiO2", "CaO", "MgO", "MnO", "Al2O3", "TiO2"]),
]
ALL_MATERIALS = MATERIALS + OUTPUTS
COMP_LABEL = dict(TFe="Total Fe", FeO="FeO", SiO2="SiO₂", CaO="CaO", MgO="MgO", MnO="MnO", Al2O3="Al₂O₃", TiO2="TiO₂",
                  C="C", H="H", Fe="Fe", Mn="Mn", Si="Si")
DERIVED = ["N_coke", "N_lime", "rho_c", "Fm_h", "Qw", "Ob", "geo", "name", "Cc0", "n_SiO2", "solid_mix", "ref"]
GEOMETRY_KEYS = [f[0] for g in GEOMETRY_FIELDS.values() for f in g]


def material(key):
    return next(mm for mm in ALL_MATERIALS if mm["key"] == key)


def analysis_of(inputs, key):
    """Analysis of one material (mass fractions) from the case inputs."""
    if key == "oil":
        return {"C": inputs["beta_C_oil"], "H": inputs["beta_H_oil"]}
    return dict(inputs.get(key, {}))


def set_analysis(inputs, key, analysis):
    if key == "oil":
        inputs["beta_C_oil"], inputs["beta_H_oil"] = analysis["C"], analysis["H"]
    else:
        inputs[key] = dict(analysis)


def oxide_summary(key, a):
    """Calculated Fe2O3 (iron-bearing materials) and sum of the listed components, in mass fraction.
    Returns (Fe2O3 or None, total of components, text)."""
    if key in ("ore", "Mn_ore", "dust") and "TFe" in a:
        fe_in_feo = a.get("FeO", 0.0) * m.M["Fe"] / m.M["FeO"]
        fe2o3 = max(a["TFe"] - fe_in_feo, 0.0) * m.M["Fe2O3"] / (2 * m.M["Fe"])
        total = fe2o3 + sum(v for k, v in a.items() if k != "TFe")
        return fe2o3, total, "Fe₂O₃ = (Total Fe − Fe in FeO) × 159.69 / 111.70"
    if key == "pig":
        return None, sum(a.values()), "C + Fe + Mn + Si"
    total = sum(a.values())
    return None, total, "sum of the listed components"


# ----------------------------------------------------------------------------- presets and library
def preset_case(furnace="A", model="1970b", mode="analyse"):
    P = m.make_parameters(furnace, model)
    inputs = {k: copy.deepcopy(v) for k, v in P.items() if k not in DERIVED}
    inputs["bed_volumes"] = {k: inputs["bed_volumes"].get(k, 0.0) for k in ["sinter", "ore", "metal", "lime", "Mn_ore", "silica", "coke"]}
    geo = {k: P["geo"][k] for k in GEOMETRY_KEYS}
    src = {mm["key"]: f"B.F. ({furnace}) — Muchi 1967" for mm in ALL_MATERIALS if mm["comps"]}
    import bfcharge
    inputs["charging"] = dict(program={k: [list(x) for x in v] for k, v in bfcharge.DEFAULT_PROGRAM.items()},
                              settings=dict(bfcharge.DEFAULTS))
    inputs["burden_mix"] = dict(on=False, ref_dp=P["dp_ore"], ref_N=P["N_ore"],
                                materials=[dict(name="Ore mix of the paper", share=1.0, size=P["dp_ore"], analysis=dict(P["ore"]))])
    return dict(app_version=APP_VERSION, name=f"B.F. ({furnace})", preset=furnace, mode=mode, dim="1D", geometry=geo, inputs=inputs,
                material_source=src, solver=dict(SOLVER_DEFAULTS))


def builtin_library():
    """{material key: {entry name: analysis}} from the two furnaces of the paper."""
    lib = {}
    for f in ("A", "D"):
        c = preset_case(f)
        for mm in ALL_MATERIALS:
            if mm["comps"]:
                lib.setdefault(mm["key"], {})[f"B.F. ({f}) — Muchi 1967"] = analysis_of(c["inputs"], mm["key"])
    return lib


def user_library_path():
    return os.path.join(os.path.expanduser("~"), ".bfmodel", "material_library.json")


def load_user_library():
    try:
        with open(user_library_path(), encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def save_user_library(lib):
    os.makedirs(os.path.dirname(user_library_path()), exist_ok=True)
    with open(user_library_path(), "w", encoding="utf-8") as f:
        json.dump(lib, f, indent=1)


def full_library():
    lib = builtin_library()
    for k, entries in load_user_library().items():
        lib.setdefault(k, {}).update({f"{n} (mine)": a for n, a in entries.items()})
    return lib


# ----------------------------------------------------------------------------- case ↔ model parameters
def get_value(inputs, key):
    if "." in key:
        a, b = key.split(".", 1); return inputs[a].get(b, 0.0)
    return inputs.get(key, 0.0)


def set_value(inputs, key, value):
    if "." in key:
        a, b = key.split(".", 1); inputs[a][b] = value
    else:
        inputs[key] = value


BURDEN_TYPES = {   # typical analyses for new burden materials (mass fractions; size in m)            [ASSUMED, typical]
    "Sinter": dict(size=0.015, analysis=dict(TFe=0.575, FeO=0.08, SiO2=0.052, CaO=0.095, MgO=0.017, MnO=0.003, Al2O3=0.018, TiO2=0.002)),
    "Pellets": dict(size=0.012, analysis=dict(TFe=0.655, FeO=0.01, SiO2=0.035, CaO=0.01, MgO=0.005, MnO=0.001, Al2O3=0.006, TiO2=0.001)),
    "Lump ore": dict(size=0.020, analysis=dict(TFe=0.630, FeO=0.005, SiO2=0.040, CaO=0.002, MgO=0.001, MnO=0.002, Al2O3=0.020, TiO2=0.001)),
}


def apply_burden_mix(inp):
    """v6: when the burden mix is on, the ore analysis is the share-weighted mix of the materials, the ore size the
    share-weighted size, and the number of ore particles per m3 changes with the size (same ore volume)."""
    bm = inp.get("burden_mix") or {}
    mats = [x for x in bm.get("materials", []) if x.get("share", 0) > 0]
    if not bm.get("on") or not mats:
        return inp
    tot = sum(x["share"] for x in mats)
    keys = set().union(*[x["analysis"].keys() for x in mats])
    inp["ore"] = {k: sum(x["share"] * x["analysis"].get(k, 0.0) for x in mats) / tot for k in keys}
    d = sum(x["share"] * x["size"] for x in mats) / tot
    inp["dp_ore"] = d
    inp["N_ore"] = bm.get("ref_N", inp["N_ore"]) * (bm.get("ref_dp", d) / d) ** 3
    inp["Ch0"], inp["CL0"] = ch0_from_raw_material(inp)
    return inp


def params_from_case(case):
    """Model parameter dictionary P from a case (same form as make_parameters)."""
    P = apply_burden_mix(copy.deepcopy(case["inputs"]))
    P["name"] = case.get("name", "case")
    P["geo"] = m.complete_geometry({k: float(v) for k, v in case["geometry"].items()})
    for k in ("n_grid", "drift_tol", "window", "max_iter", "warm_start"):
        P.pop(k, None)
    P = m.add_derived(P)
    P["ref"] = m.reference_charge(P)          # mode "estimate" starts its search from the charge of the case
    return P


def set_model(inputs, model):
    """Put the physics switches of a model into the case inputs (the top pressure and all other inputs stay)."""
    inputs.update(m.model_switches(model))


def shape_numbers(geometry):
    geo = m.complete_geometry({k: float(v) for k, v in geometry.items()})
    zz = np.linspace(0, geo["H"], 400)
    vol = float(np.trapezoid([m.area(z, geo) for z in zz], zz))
    rise_shaft = (geo["D_belly"] - geo["D_throat"]) / 2
    shaft_len = geo["L_shaft"] - geo["L_throat"]
    shaft_angle = math.degrees(math.atan2(shaft_len, rise_shaft)) if rise_shaft > 0 else 90.0
    rise_bosh = (geo["D_belly"] - geo["D_hearth"]) / 2
    bosh_angle = math.degrees(math.atan2(geo["L_bosh"], rise_bosh)) if rise_bosh > 0 else 90.0
    Qw = (400 * geo["D_belly"] + 1000 * geo["D_hearth"] + 100) * 1e3
    return dict(geo=geo, H=geo["H"], volume=vol, wall_area=m.wall_area(geo), shaft_angle=shaft_angle,
                bosh_angle=bosh_angle, Qw=Qw)


def deg_min(a):
    d = int(a); mnt = int(round((a - d) * 60))
    if mnt == 60: d, mnt = d + 1, 0
    return f"{d}° {mnt:02d}′"


def ch0_from_raw_material(inputs):
    """C_h0 and C_L0 calculated from the charge (all Fe in ore + Mn ore as Fe2O3; CaO of limestone as CaCO3)."""
    fe = inputs["W_ore"] * inputs["ore"]["TFe"] + inputs["W_Mn_ore"] * inputs["Mn_ore"].get("TFe", 0.0)
    ch0 = fe / m.M["Fe"] / 2 / inputs["Fs"]
    cl0 = inputs["W_lime"] * inputs["lime"].get("CaO", 0.0) / m.M["CaO"] / inputs["Fs"]
    return ch0, cl0


# ----------------------------------------------------------------------------- checks
def validate(case):
    """List of (level, message); level is 'error' (cannot run) or 'warning'."""
    out = []
    g = case["geometry"]; inp = case["inputs"]
    if g["L_throat"] >= g["L_shaft"]:
        out.append(("error", "Furnace Dimension: the straight throat must be shorter than 'Stock line → top of belly'."))
    if g["D_throat"] >= g["D_belly"]:
        out.append(("warning", "Furnace Dimension: the throat is not narrower than the belly."))
    if g["D_hearth"] > g["D_belly"]:
        out.append(("warning", "Furnace Dimension: the hearth is wider than the belly (the bosh would open downwards)."))
    for mm in ALL_MATERIALS:
        if not mm["comps"]:
            continue
        a = analysis_of(inp, mm["key"])
        if any(v < 0 for v in a.values()):
            out.append(("error", f"Raw Material: {mm['name']} has a negative component."))
        _, total, _ = oxide_summary(mm["key"], a)
        if total > 1.0005:
            out.append(("error", f"Raw Material: the components of {mm['name']} add up to {100 * total:.2f} % (more than 100 %)."))
    if inp["W_ore"] <= 0 or inp["W_coke"] <= 0:
        out.append(("error", "Raw Material: ore and coke rates must be larger than zero."))
    if inp["Twe"] <= inp["Twi"]:
        out.append(("warning", "Parameter: cooling water out should be warmer than cooling water in."))
    ch0, _ = ch0_from_raw_material(inp)
    if abs(ch0 / inp["Ch0"] - 1) > 0.05:
        out.append(("warning", f"Parameter: C_h0 = {inp['Ch0']:.3f} but the raw material gives {ch0:.3f} kmol/m³ "
                               "(differs by more than 5 %). Use 'Calculate from raw material' if you changed the ore."))
    return out


def boundary_check(case):
    """Fast boundary conditions (no march): overall balance, slag, tuyere and top values. Returns a DataFrame."""
    P = params_from_case(case)
    mb = m.overall_material_balance(P); Ws = m.slag_rate(P, mb["Wp"]); rw = m.raceway_conditions(P)
    U = m.wall_heat_transfer_coefficient(P, 572.0, rw["Tm"])
    rows = [("Pig iron rate W_p", mb["Wp"] / 1e3, "t/hr"), ("Slag rate W_s", Ws / 1e3, "t/hr"),
            ("Top gas flow F₀ (overall balance)", mb["F0"], "Nm³/hr"), ("Top gas CO x₀ (overall balance)", mb["x0"], "–"),
            ("Top gas CO₂ y₀ (overall balance)", mb["y0"], "–"),
            ("Tuyere gas flow F₁", rw["F1"], "Nm³/hr"), ("Tuyere gas CO x₁", rw["x1"], "–"), ("Tuyere gas H₂ w₁", rw["w1"], "–"),
            ("Flame temperature T_t (Eq. 91)", rw["Tt"], "K"), ("Mean gas temperature at the tuyere T_m", rw["Tm"], "K"),
            ("Top solid temperature t₀ (for T₀ = 572 K)", m.top_solid_temperature(P, 572.0), "K"),
            ("Wall heat loss Q_w (Eq. 106)", P["Qw"] / 1e6, "10⁶ kcal/hr"), ("Wall coefficient U", U, "kcal/m² hr K")]
    return pd.DataFrame(rows, columns=["quantity", "value", "unit"])


# ----------------------------------------------------------------------------- results
def kpis(res):
    s = m.summary(res); P = res["P_used"]; model = P.get("model", "1967"); mode = res.get("mode", "analyse")
    rows = [("Model / mode", f"{model} · {mode} · heat balance: {HEAT_METHOD_SHORT.get(P.get('heat_method', 'paper'), '?')}"
                            + (" · kinetics: later onset" if P.get("kinetics") == "high_E" else ""))]
    if "rw" in res:
        rows.append(("Flame temperature RAFT", f"{res['rw']['Tt']:.0f} K ({res['rw']['Tt'] - 273.15:.0f} °C)"))
    if P.get("W_pci", 0.0) > 0:
        rows.append(("PCI rate", f"{P['W_pci'] / (res['mb']['Wp'] / 1e3):.0f} kg/t pig ({P['W_pci'] / 1e3:.1f} t/hr)"))
    if mode == "estimate":
        o = res.get("outer")
        rows += [("Pig iron rate W_p (result)", f"{s['pig iron rate W_p (t/hr)']:.1f} t/hr"),
                 ("Carbon ratio C_r (result)", f"{s['carbon ratio C_r (kg C/t pig)']:.0f} kg C/t pig"),
                 ("Ore / coke rate found", f"{P['W_ore'] / 1e3:.1f} / {P['W_coke'] / 1e3:.2f} t/hr"),
                 (("f_s at the tuyere (target)", f"{s['f_s at the tuyere']:.4f} ({res.get('fs_target', P.get('fs_target', 0.995)):.4f})")
                  if P.get("heat_method", "paper") == "paper" or not P.get("hearth", True) else
                  ("Charge condition", f"hot metal at {P.get('T_hm_target', 1723.0):.0f} K, f_s at the tuyere {s['f_s at the tuyere']:.3f}")),
                 ("Charge search", ("found" if res.get("outer_converged") else "NOT converged")
                  + (f", {len(o)} steps, {res.get('seconds_total', 0):.0f} s" if o is not None else ""))]
    else:
        rows += [("Pig iron rate W_p (overall balance)", f"{s['pig iron rate W_p (t/hr)']:.1f} t/hr"),
                 ("Carbon ratio C_r (charge)", f"{s['carbon ratio C_r (kg C/t pig)']:.0f} kg C/t pig"),
                 ("f_s at the tuyere", f"{s['f_s at the tuyere']:.3f}")]
    if P.get("wgs_rate") or P.get("silica"):
        rows += [("H₂ utilisation at the top", f"{100 * s['H2 utilisation at the top v0/(w0+v0)']:.1f} %")]
    if P.get("silica"):
        rows += [("Si from silica reduction (R8)", f"{s['Si from silica reduction (wt % of pig)']:.3f} wt %")]
    h = res.get("hearth")
    if h:
        rows += [("Hot metal T (hearth)", f"{h['T_hm']:.0f} K"), ("Hot metal C / Si / Mn", f"{h['C']:.2f} / {h['Si']:.2f} / {h['Mn']:.2f} %")]
    rows += [("Top dust (calculated)", f"{P['W_dust'] / 1e3:.2f} t/hr")]
    return rows + [("Top gas temperature T₀", f"{s['top gas temperature T0 (K)']:.1f} K"),
            ("Top solid temperature t₀", f"{s['top solid temperature t0 (K)']:.1f} K"),
            ("Top gas CO / CO₂", f"{s['top CO x0']:.3f} / {s['top CO2 y0']:.3f}"),
            ("CO utilisation", f"{100 * s['CO utilisation y0/(x0+y0)']:.1f} %"),
            ("Melting starts at", f"{s['melting starts at z (m)']:.2f} m" if s['melting starts at z (m)'] < res['Z'][-1] else "not reached"),
            ("f_s when melting starts", f"{s['f_s when melting starts']:.3f}"),
            ("Pressure drop", f"{s['pressure drop top->tuyere (kgf/m2)']:.0f} kgf/m²"),
            ("Solver", ("converged" if res["converged"] else ("stopped by user" if res.get("stopped") else "NOT converged"))
             + f", {len(res['history'])} sweeps, {res['seconds']:.0f} s")]


# plant data and the paper's own calculation for the Compare table (Muchi 1967 Tables 3-5, Table 4; Fig. 6)
PLANT = {"A": {"Pig iron (t/hr)": "145.6", "Carbon ratio (kg C/t)": "463", "T₀ (K)": "572 (paper calc.)",
               "CO / CO₂ at top": "0.239 / 0.184 (paper calc.)", "CO utilisation": "43.5 % (paper calc.)",
               "Hot metal T (K)": "1723", "Hot metal C / Si / Mn (%)": "4.59 / 0.58 / 0.76", "Slag (t/hr)": "41.7",
               "Melting at (m)": "≈ 24 (Fig. 6)"},
         "D": {"Pig iron (t/hr)": "124.3 (paper calc.)", "T₀ (K)": "575 (paper calc.)",
               "CO / CO₂ at top": "0.224 / 0.198 (paper calc.)", "CO utilisation": "46.9 % (paper calc.)",
               "Hot metal T (K)": "1750", "Hot metal C / Si / Mn (%)": "4.78 / 0.76 / 1.00", "Melting at (m)": "≈ 22 (Fig. 7)"}}


def plant_kpis(P):
    """Rows (same names as compare_kpis) with the plant / paper values of the furnace of P."""
    d = PLANT.get(P.get("name", "A")[:1], {})
    return [("Model", "plant / paper"), ("Mode", "–")] + list(d.items())


def compare_kpis(res):
    """Fixed list of numbers for the Compare table (the same rows for every model and mode)."""
    s = m.summary(res); h = res.get("hearth") or {}
    extra = [("Hot metal T (K)", f"{h['T_hm']:.0f}" if h else "–"),
             ("Hot metal C / Si / Mn (%)", f"{h['C']:.2f} / {h['Si']:.2f} / {h['Mn']:.2f}" if h else "–"),
             ("Slag (t/hr)", f"{res['Ws'] / 1e3:.1f}"),
             ("Heat balance", HEAT_METHOD_SHORT.get(res["P_used"].get("heat_method", "paper"), "?")),
             ("Kinetics", "later onset" if res["P_used"].get("kinetics") == "high_E" else "paper"),
             ("Dimension", ("2-D grid (Yagi 1982)" if res.get("method") == "yagi_grid" else "2-D rings") if res.get("dim") == "2D" else "1-D")]
    return extra[3:] + [("Model", res["P_used"].get("model", "1967")), ("Mode", res.get("mode", "analyse")),
            ("T₀ (K)", f"{s['top gas temperature T0 (K)']:.1f}"),
            ("CO / CO₂ at top", f"{s['top CO x0']:.3f} / {s['top CO2 y0']:.3f}"),
            ("CO utilisation", f"{100 * s['CO utilisation y0/(x0+y0)']:.1f} %"),
            ("Melting at (m)", f"{s['melting starts at z (m)']:.2f}"), ("f_s at tuyere", f"{s['f_s at the tuyere']:.3f}"),
            ("Pig iron (t/hr)", f"{s['pig iron rate W_p (t/hr)']:.1f}"), ("Carbon ratio (kg C/t)", f"{s['carbon ratio C_r (kg C/t pig)']:.0f}"),
            ("Δp (kgf/m²)", f"{s['pressure drop top->tuyere (kgf/m2)']:.0f}")] + extra[:3]


PROFILE_COLUMNS = [("Z", "z (m)"), ("T", "T gas (K)"), ("t", "t solid (K)"), ("fs", "f_s"), ("fl", "f_l"), ("x", "x CO"),
                   ("y", "y CO2"), ("w", "w H2"), ("v", "v H2O"), ("F", "F (Nm3/hr)"), ("P", "p (kgf/m2)"),
                   ("rhob", "rho_b (kg/m3 bed)"), ("rho_N", "rho gas (kg/Nm3)"), ("u_gas", "u gas (m/s)"),
                   ("R1", "R1"), ("R2", "R2"), ("R3", "R3"), ("R4", "R4"), ("R5", "R5"), ("R6", "R6"), ("R7", "R7"), ("R8", "R8"),
                   ("fc", "f_c coke conversion"), ("fsi", "f_Si silica reduced"), ("Cs", "C_s (kcal/kg K)"),
                   ("Fe2O3", "Fe2O3 % (iron-bearing)"), ("Fe3O4", "Fe3O4 %"), ("FeO", "FeO %"), ("Fe", "Fe metal %"),
                   ("Fe_content", "Fe content of iron-bearing solid %"),
                   ("hp", "h_p (kcal/m2 hr K)"), ("Re", "Re")]


def profiles_table(res):
    data = dict(res); data.update(m.burden_composition(res))
    df = pd.DataFrame({lab: np.asarray(data[k]) for k, lab in PROFILE_COLUMNS})
    for k, v in m.burden_amounts(res).items():
        df[f"{k} (t/hr, ore part)"] = v
    return df


def inputs_table(case):
    rows = [("case name", case["name"], "")]
    rows += [(f"geometry: {k}", v, "m") for k, v in case["geometry"].items()]
    for k, v in case["inputs"].items():
        if isinstance(v, dict):
            rows += [(f"{k}: {kk}", vv, "") for kk, vv in v.items()]
        else:
            rows.append((k, v, ""))
    rows += [(f"material source: {k}", v, "") for k, v in case.get("material_source", {}).items()]
    rows += [(f"solver: {k}", v, "") for k, v in case["solver"].items()]
    return pd.DataFrame(rows, columns=["input", "value", "unit"]).astype({"value": str})


def export_excel(path, case, res):
    s = m.summary(res); s.pop("sweeps", None)
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame(list(s.items()), columns=["result", "value"]).to_excel(xw, sheet_name="Summary", index=False)
        profiles_table(res).to_excel(xw, sheet_name="Profiles", index=False)
        pd.DataFrame(list(m.conservation_checks(res).items()), columns=["check", "value"]).to_excel(xw, sheet_name="Balance check", index=False)
        boundary_check(case).to_excel(xw, sheet_name="Boundary conditions", index=False)
        inputs_table(case).to_excel(xw, sheet_name="Inputs", index=False)
        res["history"].to_excel(xw, sheet_name="Convergence", index=False)
        if res.get("outer") is not None:
            res["outer"].to_excel(xw, sheet_name="Charge search (v3)", index=False)
        if res.get("hearth"):
            import bfhearth
            pd.DataFrame(bfhearth.hearth_table(res["hearth"]), columns=["hearth result", "value"]).to_excel(xw, sheet_name="Hearth", index=False)
        try:
            import bfbalance
            pd.DataFrame(bfbalance.balance_rows(res), columns=["balance", "in/out", "stream", "value", "unit", "% of input"]).to_excel(
                xw, sheet_name="Mass & energy balance", index=False)
        except Exception:
            pass
        if res.get("dim") == "2D":
            import bf2d
            pd.DataFrame(bf2d.ring_table(res)).to_excel(xw, sheet_name="Rings (2-D)", index=False)
            pd.DataFrame(bf2d.kpis(res), columns=["result", "value"]).to_excel(xw, sheet_name="2-D summary", index=False)
            g = res.get("grid")
            if g is not None:                                  # v8.1: gas flow field of the Yagi grid
                rows = []
                for i in range(len(g["r_mid"])):
                    for j, z in enumerate(g["Z"]):
                        rows.append({"column": i + 1, "r/R": g["r_mid"][i], "z (m)": z, "pressure (kgf/m2)": g["P"][i][j],
                                     "gas flow up (Nm3/hr)": g["Fn"][i][j],
                                     "gas to next column outward (Nm3/hr)": g["Frad"][i][j] if i < len(g["r_mid"]) - 1 else 0.0,
                                     "gas T (K)": res["rings"][i]["T"][j], "solid t (K)": res["rings"][i]["t"][j],
                                     "CO": res["rings"][i]["x"][j], "CO2": res["rings"][i]["y"][j]})
                pd.DataFrame(rows).to_excel(xw, sheet_name="Grid gas flow (Yagi)", index=False)
        for ws in xw.book.worksheets:
            for col in ws.columns:
                ws.column_dimensions[col[0].column_letter].width = max(12, min(48, max(len(str(c.value or "")) for c in col) + 2))


def save_case(path, case):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(case, f, indent=1, ensure_ascii=False)


def load_case(path):
    with open(path, encoding="utf-8") as f:
        case = json.load(f)
    inp = case.get("inputs", {})
    if "model" not in inp:                                 # app 1.0 (1967 only) or 2.0 ("version" 1, 2, 3) files
        v = int(inp.pop("version", 1))
        inp["model"] = {1: "1967", 2: "1970a", 3: "1970b"}.get(v, "1967")
        case.setdefault("mode", "estimate" if v == 3 else "analyse")
    inp.pop("version", None)
    base = preset_case(case.get("preset", "A"), inp["model"])   # fill anything missing (older files)
    for k in ("geometry", "inputs", "solver", "material_source"):
        merged = copy.deepcopy(base[k]); merged.update(case.get(k, {})); case[k] = merged
    case.setdefault("mode", "analyse"); case.setdefault("dim", "1D")
    if case["inputs"].get("gas_flow") == "yagi":            # v8 files: Yagi gas flow on rings -> v8.1 Yagi grid
        case["inputs"]["gas_flow"] = "split"
        if case["dim"] == "2D": case["dim"] = "2DY"
    case.setdefault("name", os.path.splitext(os.path.basename(path))[0])
    return case
