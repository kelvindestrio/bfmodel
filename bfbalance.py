"""Whole-furnace balances of a result: carbon, iron, oxygen (kg/hr) and energy (kcal/hr).

Inputs and outputs are the streams of the furnace (burden, blast, oil -> top gas, dust, hot metal, slag) with the
values the model calculated (top gas from the solved profiles, hot metal and slag from the overall balance and the
hearth). "Closure" = (in - out) / in. A 1-D run and a 2-D run (all rings together) are treated the same way.

Oxygen: only the oxygen that moves is counted - blast O2 and moisture, the removable oxygen of the iron oxides, the
oxygen of the SiO2/MnO that is reduced to Si/Mn, and the CO2 of the limestone. Oxygen that stays in the slag oxides
(CaO, SiO2, Al2O3, MgO ...) goes in and out unchanged and is left out.

Energy: standard heats of reaction at 25 C and sensible heats from 25 C. The enthalpies of hot metal and slag use
typical values (about 280 and 430 kcal/kg at 1500 C), so the energy balance is an engineering check (a few %),
not an exact identity of the model equations.
"""
import numpy as np
import bfmodel as m

NM3 = m.NM3
MW = dict(C=12.011, Fe=55.85, O=16.0, Si=28.09, Mn=54.94, FeO=71.85, Fe2O3=159.69, CaCO3=100.09, H2O=18.015)


def _top_gas(res):
    """kmol/hr of CO, CO2, H2, H2O and N2 and the mixed temperature of the top gas."""
    parts = res["rings"] if res.get("dim") == "2D" else [res]
    out = dict(CO=0.0, CO2=0.0, H2=0.0, H2O=0.0, N2=0.0); HT = 0.0; F = 0.0
    for r in parts:
        n = r["F"][0] / NM3
        out["CO"] += n * r["x"][0]; out["CO2"] += n * r["y"][0]; out["H2"] += n * r["w"][0]; out["H2O"] += n * r["v"][0]
        out["N2"] += n * (1 - r["x"][0] - r["y"][0] - r["w"][0] - r["v"][0])
        HT += r["F"][0] * r["T"][0]; F += r["F"][0]
    out["T"] = HT / F; out["F"] = F
    return out


def _fe_split(c):
    """kg Fe per kg material as Fe2O3 and as FeO (metallic Fe not included)."""
    fe_feo = c.get("FeO", 0.0) * MW["Fe"] / MW["FeO"]
    return max(c.get("TFe", 0.0) - fe_feo, 0.0), fe_feo


def balances(res):
    P = res["P_used"]; g = _top_gas(res)
    h = res.get("hearth")
    Wp = res["mb"]["Wp"] if res.get("dim") != "2D" else sum(r["mb"]["Wp"] for r in res["rings"])
    pig = P["pig"] if not h else dict(C=h["C"] / 100, Si=h["Si"] / 100, Mn=h["Mn"] / 100, Fe=h["Fe"] / 100)
    T_hm = h["T_hm"] if h else P.get("t_pig", 1723.0); T_sl = h["T_slag"] if h else P.get("t_slag", 1753.0)
    Ws = res["Ws"]
    blast = 60.0 * P["Fb"]; O2b = (0.21 + P["O2_enrich"]) * blast / NM3; H2Ob = blast * P["Vb"] / 18000.0
    n_lime = P["W_lime"] / MW["CaCO3"]
    d = P["dust"]; dust_fe3, dust_fe2 = _fe_split(d)
    ore_fe3, ore_fe2 = _fe_split(P["ore"]); mn_fe3, mn_fe2 = _fe_split(P["Mn_ore"])

    pcC = P.get("W_pci", 0.0) * P.get("pci", {}).get("C", 0.0); i_ = m.injectants(P)
    C_in = [("Coke", P["W_coke"] * P["coke"]["C"]), ("Oil", P["W_oil"] * P["beta_C_oil"]), ("Coal (PCI)", pcC),
            ("Limestone (CaCO₃)", n_lime * MW["C"])]
    C_in = [(n_, v) for n_, v in C_in if v > 0 or n_ == "Coke"]
    C_out = [("Top gas CO", g["CO"] * MW["C"]), ("Top gas CO₂", g["CO2"] * MW["C"]), ("Hot metal", Wp * pig["C"]),
             ("Dust", P["W_dust"] * d.get("C", 0.0))]

    Fe_in = [("Iron ore", P["W_ore"] * P["ore"]["TFe"]), ("Mn ore", P["W_Mn_ore"] * P["Mn_ore"].get("TFe", 0.0)),
             ("Scrap", P["W_metal_Fe"])]
    Fe_out = [("Hot metal", Wp * pig["Fe"]), ("Dust", P["W_dust"] * d.get("TFe", 0.0))]

    O_ox = lambda W, fe3, fe2: W * (fe3 * 1.5 + fe2) / MW["Fe"] * MW["O"]
    O_in = [("Blast O₂", 2 * O2b * MW["O"]), ("Blast moisture", H2Ob * MW["O"]),
            ("Iron ore (Fe₂O₃, FeO)", O_ox(P["W_ore"], ore_fe3, ore_fe2)), ("Mn ore (Fe₂O₃, MnO reduced)",
             O_ox(P["W_Mn_ore"], mn_fe3, mn_fe2) + Wp * pig["Mn"] / MW["Mn"] * MW["O"]),
            ("SiO₂ reduced to Si", Wp * pig["Si"] / MW["Si"] * 2 * MW["O"]), ("Limestone CO₂", n_lime * 2 * MW["O"]),
            ("Coal O and moisture (PCI)", (2 * i_["O2"] + i_["H2O"]) * MW["O"])]
    O_in = [(n_, v) for n_, v in O_in if v > 0 or n_.startswith("Blast O")]
    O_out = [("Top gas CO", g["CO"] * MW["O"]), ("Top gas CO₂", g["CO2"] * 2 * MW["O"]), ("Top gas H₂O", g["H2O"] * MW["O"]),
             ("Dust (FeO, Fe₂O₃)", O_ox(P["W_dust"], dust_fe3, dust_fe2))]

    # ---- energy, kcal/hr ----
    kJ = 1 / 4.184                                                    # kJ -> kcal
    C_lime = n_lime                                                   # kmol C of limestone CO2
    E_in = [("Hot blast (sensible)", blast * 0.336 * (P["Tb"] - 298) + H2Ob * NM3 * 0.41 * (P["Tb"] - 298)),
            ("C burnt to CO", g["CO"] * 110.5e3 * kJ),
            ("C burnt to CO₂", max(g["CO2"] - C_lime, 0.0) * 393.5e3 * kJ),
            ("H₂ burnt to H₂O (net)", max(g["H2O"] - H2Ob, 0.0) * 241.8e3 * kJ)]
    Fe_ore3 = P["W_ore"] * ore_fe3 + P["W_Mn_ore"] * mn_fe3 - P["W_dust"] * dust_fe3
    Fe_ore2 = P["W_ore"] * ore_fe2 + P["W_Mn_ore"] * mn_fe2 - P["W_dust"] * dust_fe2
    H_hm = 280.0 * (T_hm - 298) / (1773 - 298); H_sl = 430.0 * (T_sl - 298) / (1773 - 298)
    E_out = [("Reduce Fe₂O₃ → Fe", Fe_ore3 / (2 * MW["Fe"]) * 824.2e3 * kJ),
             ("Reduce FeO → Fe", Fe_ore2 / MW["Fe"] * 272.0e3 * kJ),
             ("Reduce SiO₂, MnO", Wp * pig["Si"] / MW["Si"] * 910.7e3 * kJ + Wp * pig["Mn"] / MW["Mn"] * 385.2e3 * kJ),
             ("Limestone CO₂ out", n_lime * 178.0e3 * kJ),
             ("Blast moisture split", min(g["H2O"] - H2Ob, 0.0) * -241.8e3 * kJ),
             ("Hot metal (sensible)", Wp * H_hm), ("Slag (sensible)", Ws * H_sl),
             ("Top gas (sensible)", g["F"] * 0.33 * (g["T"] - 298)),
             ("Shaft wall loss", P["Qw"]), ("Hearth loss", float(P.get("Q_hearth", 0.0)) if h else 0.0),
             ("Coal decomposition (PCI)", P.get("W_pci", 0.0) * P.get("dH_pci", 1000.0) * kJ)]
    E_out = [(n, v) for n, v in E_out if abs(v) > 1.0]

    out = {}
    for key, (i, o, unit) in dict(C=(C_in, C_out, "kg/hr"), Fe=(Fe_in, Fe_out, "kg/hr"), O=(O_in, O_out, "kg/hr"),
                                  Energy=(E_in, E_out, "kcal/hr")).items():
        ti, to = sum(v for _, v in i), sum(v for _, v in o)
        out[key] = dict(inputs=i, outputs=o, total_in=ti, total_out=to, closure=100 * (ti - to) / ti, unit=unit)
    return out


def balance_rows(res):
    """Rows for the result table: (balance, direction, stream, value, unit, % of input)."""
    rows = []
    for key, b in balances(res).items():
        scale, unit = (1e-6, "10⁶ kcal/hr") if key == "Energy" else (1e-3, "t/hr")
        for direction, lst in (("in", b["inputs"]), ("out", b["outputs"])):
            for name, v in lst:
                rows.append((key, direction, name, v * scale, unit, 100 * v / b["total_in"]))
        rows.append((key, "total in", "", b["total_in"] * scale, unit, 100.0))
        rows.append((key, "total out", "", b["total_out"] * scale, unit, 100 * b["total_out"] / b["total_in"]))
        rows.append((key, "closure", "(in − out) / in", b["closure"], "%", float("nan")))
    return rows


def model_checks(res):
    """Checks of the model's own equations (not the standard-data balance above). Rows (name, value)."""
    import bfrist
    P = res["P_used"]; parts = res["rings"] if res.get("dim") == "2D" else [res]
    rows = []
    cc = [m.conservation_checks(r) for r in parts]
    worst = lambda key: max((c[key] for c in cc), key=abs)
    rows.append(("Shaft energy, model equations (gas vs solids)", f"{worst('energy error (% of gas heat at tuyere)'):+.2f} %"))
    rows.append(("Shaft carbon, model equations (zone)", f"{worst('carbon error, zone (%)'):+.2f} %"))
    need = sum(m.carbon_needed(r) for r in parts); have = sum(r["P_used"]["W_coke"] for r in parts)
    rows.append(("Coke the model uses / coke charged", f"{need / 1e3:.2f} / {have / 1e3:.2f} t/hr"))
    rows.append(("Coke surplus (+) or shortage (−)", f"{(have - need) / 1e3:+.2f} t/hr ({100 * (have - need) / have:+.1f} %)"))
    h = res.get("hearth")
    if h:
        method = P.get("heat_method", "paper")
        rows.append(("Hearth energy balance", "closed by construction" if method != "rist" else "Rist lower zone"))
        rw = res.get("rw", parts[0].get("rw", {}))
        if method == "coupled":
            rows.append(("Heat the liquid takes near the raceway", f"{h.get('heat_gained', 0) / 1e6:.2f} × 10⁶ kcal/hr"))
            rows.append(("Raceway gas / bosh gas after the hearth", f"{rw.get('Tm_raceway', rw.get('Tm', 0)):.0f} / {rw.get('Tm', 0):.0f} K"))
        rows.append(("Hearth CO into the bosh gas", f"{h.get('CO_kmol', 0):.0f} kmol/hr"))
        try:
            R = bfrist.rist(res, T_R=P.get("T_R", 1273.0), wall_share_lower=P.get("rist_wall_share", 0.5))
            rows.append(("Rist lower-zone heat balance (diagnostic)", f"{R['heat_closure']:+.1f} %"))
            rows.append(("Carbon C/Fe: model / Rist minimum", f"{R['mu']:.2f} / {R['mu_min']:.2f}"))
        except Exception:
            pass
    return rows
