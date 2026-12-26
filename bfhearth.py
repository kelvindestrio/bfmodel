"""Hearth sub-model: one well-mixed liquid pool below the tuyeres.

Liquid iron and slag arrive from the shaft model (1-D, or all rings of the 2-D model) at the tuyere level, at the
solid/liquid temperature t_in and with part of the iron still as FeO (f_s < 1). In the pool:
  * the last FeO is reduced by coke:               FeO + C  = Fe + CO
  * silicon and manganese move from slag to metal: SiO2 + 2C = Si + 2CO,  MnO + C = Mn + CO
  * the metal dissolves carbon up to saturation
  * energy: heat brought by the liquid + heat picked up near the raceway
            - reaction heat - hearth heat loss = heat leaving with hot metal and slag   ->  T_hm

Si and Mn: the real hearth is far from slag-metal equilibrium, so the model uses an equilibrium-type partition
L(T) = [%X]/(%XO) = eta exp(-dH/RT). The approach factors eta and the raceway heat factor phi are set on
B.F. (A) with model 1970b (it then gives the measured 1723 K, 0.58 % Si, 0.76 % Mn). They are fixed constants
for every other input, so the hot metal temperature and composition are predicted.

v5 "coupled" heat method (default): the pool is heated by the raceway gas like a well-mixed exchanger,
Q_rw = phi cp (T_rw - T_hm) (phi = number of transfer units), and Q_rw is TAKEN from the bosh gas; the hearth CO
enters the bosh gas at the hot metal temperature (bfmodel.raceway_conditions). In v4 both were free, so energy was
counted twice. calibrate_hearth() sets eta_Si, eta_Mn and phi again for any case.
"""
import numpy as np

R = 8.314
M = dict(Fe=55.85, C=12.011, Si=28.09, Mn=54.94, O=16.0, SiO2=60.08, MnO=70.94, FeO=71.85)
KCAL = 4.184

DEFAULTS = dict(
    Q_hearth=2.0e6,          # kcal/hr, heat lost through hearth walls and bottom   [input]
    cp_metal=0.20,           # kcal/(kg K), liquid iron
    cp_slag=0.30,            # kcal/(kg K), liquid slag
    dT_slag=30.0,            # K, slag leaves this much hotter than the metal (plant data: 1753 - 1723)
    dH_FeO=130e3,            # J/mol Fe,  FeO(l) + C = Fe(l) + CO
    dH_Si=591e3,             # J/mol Si,  SiO2 + 2C = [Si] + 2CO
    dH_Mn=260e3,             # J/mol Mn,  MnO(l) + C = [Mn] + CO
    dH_C=21e3,               # J/mol C,   C(s) = [C]  (dissolution)
    eta_Si=1.3935e16,        # approach factor for Si     (set once on B.F. (A), model 1970b)
    eta_Mn=4.3320e7,         # approach factor for Mn     (set once on B.F. (A), model 1970b)
    phi_rw=0.789,            # share of (raceway gas T - liquid T) gained by the dripping liquid (set once, as above)
)


def c_saturation(T, Si, Mn):
    """Carbon saturation in hot metal, wt %  (T in K, Si and Mn in wt %)."""
    return 1.30 + 2.57e-3 * (T - 273.15) - 0.31 * Si + 0.028 * Mn


def inflow(res):
    """What arrives at the tuyere level from one shaft result (kg/hr, kmol/hr, K)."""
    from bfmodel import slag_SiO2
    P = res["P_used"]
    src = [(P["W_ore"], P["ore"]), (P["W_coke"], P["coke"]), (P["W_Mn_ore"], P["Mn_ore"]), (P["W_lime"], P["lime"])]
    tot = lambda ox: sum(W * c.get(ox, 0.0) for W, c in src) - P["W_dust"] * P["dust"].get(ox, 0.0)
    fsi = res["fsi"][-1] if P.get("silica") else 0.0
    n_SiO2 = slag_SiO2(P)
    return dict(Wp=res["mb"]["Wp"], Ws=res["Ws"], t_in=float(res["t"][-1]), T_rw=float(res["rw"].get("Tm_raceway", res["rw"]["Tm"])),
                nFe_FeO=(1.0 - res["fs"][-1]) * 3.0 * P["Ch0"] * P["Fs"],      # kmol/hr Fe still as FeO
                SiO2_kg=n_SiO2 * M["SiO2"], Si_shaft_kg=fsi * n_SiO2 * M["Si"], MnO_kg=tot("MnO"))


def combine(flows):
    """Mix the liquids of several shaft results (the rings of the 2-D model) into one pool inflow."""
    out = {k: sum(f[k] for f in flows) for k in ("Wp", "Ws", "nFe_FeO", "SiO2_kg", "Si_shaft_kg", "MnO_kg")}
    w = [f["Wp"] * DEFAULTS["cp_metal"] + f["Ws"] * DEFAULTS["cp_slag"] for f in flows]
    out["t_in"] = sum(wi * f["t_in"] for wi, f in zip(w, flows)) / sum(w)
    out["T_rw"] = sum(wi * f["T_rw"] for wi, f in zip(w, flows)) / sum(w)
    return out


def _split(oxide_kg, L, Wp, Ws, mw_ratio):
    """kg/hr of element X in the metal when [%X] = L (%XO) and the oxide not reduced stays in the slag."""
    return oxide_kg * Wp * L / (Ws + Wp * L * mw_ratio)


def solve_hearth(res_or_inflow, verbose=False, **kw):
    """Hot metal temperature and composition from the hearth pool. Returns a dict."""
    p = dict(DEFAULTS, **{k: v for k, v in kw.items() if v is not None})
    f = res_or_inflow if "t_in" in res_or_inflow else inflow(res_or_inflow)
    Wp, Ws = f["Wp"], f["Ws"]
    rSi, rMn = M["SiO2"] / M["Si"], M["MnO"] / M["Mn"]
    K = lambda dH, T: np.exp(-dH / (R * T))
    cpF = Wp * p["cp_metal"] + Ws * p["cp_slag"]

    def heats(T):
        Si_kg = _split(f["SiO2_kg"], p["eta_Si"] * K(p["dH_Si"], T), Wp, Ws, rSi)
        Mn_kg = _split(f["MnO_kg"], p["eta_Mn"] * K(p["dH_Mn"], T), Wp, Ws, rMn)
        Si, Mn = 100 * Si_kg / Wp, 100 * Mn_kg / Wp
        C = c_saturation(T, Si, Mn)
        Q = {"hearth heat loss": p["Q_hearth"],
             "last FeO reduced": f["nFe_FeO"] * p["dH_FeO"] / KCAL,
             "Si reduced (− = Si re-oxidised)": (Si_kg - f["Si_shaft_kg"]) / M["Si"] * p["dH_Si"] / KCAL,
             "Mn reduced": Mn_kg / M["Mn"] * p["dH_Mn"] / KCAL,
             "C dissolved": C / 100 * Wp / M["C"] * p["dH_C"] / KCAL,
             "slag hotter than metal": Ws * p["cp_slag"] * p["dT_slag"]}
        return Si, Mn, C, Q

    outlet = p.get("exchange", "inlet") == "outlet"
    # heat picked up near the raceway: v4 ("inlet"): phi cp (T_rw - t_in), fixed by the arriving liquid;
    # v5 coupled ("outlet"): phi cp (T_rw - T_hm), a well-mixed pool heated by the gas (phi = number of transfer units),
    # so a hotter liquid or less FeO always gives a hotter hearth, for any phi > 0.
    Q_of = (lambda T: p["phi_rw"] * cpF * (f["T_rw"] - T)) if outlet else (lambda T: p["phi_rw"] * cpF * (f["T_rw"] - f["t_in"]))
    T = f["t_in"] - 150.0
    for _ in range(300):
        Si, Mn, C, Q = heats(T)
        if outlet:                                       # cp (T - t_in) = phi cp (T_rw - T) - sum Q
            T_new = (f["t_in"] + p["phi_rw"] * f["T_rw"] - sum(Q.values()) / cpF) / (1.0 + p["phi_rw"])
        else:
            T_new = f["t_in"] + (Q_of(T) - sum(Q.values())) / cpF
        if abs(T_new - T) < 0.01:
            T = T_new; break
        T = 0.5 * T + 0.5 * T_new
    Si, Mn, C, Q = heats(T)
    Q_rw = Q_of(T)
    Fe = 100 - C - Si - Mn
    slag = dict(SiO2=(f["SiO2_kg"] - Si / 100 * Wp * rSi), MnO=(f["MnO_kg"] - Mn / 100 * Wp * rMn))
    CO = f["nFe_FeO"] + 2 * (Si / 100 * Wp - f["Si_shaft_kg"]) / M["Si"] + Mn / 100 * Wp / M["Mn"]   # kmol/hr
    out = dict(T_hm=T, T_slag=T + p["dT_slag"], C=C, Si=Si, Mn=Mn, Fe=Fe, t_in=f["t_in"], T_rw=f["T_rw"], CO_kmol=CO,
               heat=Q, heat_gained=Q_rw, Wp=Wp, Ws=Ws, slag_SiO2_pct=100 * slag["SiO2"] / Ws, slag_MnO_pct=100 * slag["MnO"] / Ws)
    if verbose:
        print(f"  hearth: liquid in {f['t_in']:.0f} K -> hot metal {T:.0f} K, slag {T + p['dT_slag']:.0f} K; "
              f"Fe {Fe:.2f}, C {C:.2f}, Si {Si:.2f}, Mn {Mn:.2f} wt %")
    return out


# ----------------------------------------------------------------------------- Rist method for the hot metal
def comp_at(f, T, **kw):
    """Hot metal composition (wt %) at temperature T from the slag-metal partition of the pool."""
    p = dict(DEFAULTS, **kw); Wp, Ws = f["Wp"], f["Ws"]
    K = lambda dH: np.exp(-dH / (R * T))
    Si_kg = _split(f["SiO2_kg"], p["eta_Si"] * K(p["dH_Si"]), Wp, Ws, M["SiO2"] / M["Si"])
    Mn_kg = _split(f["MnO_kg"], p["eta_Mn"] * K(p["dH_Mn"]), Wp, Ws, M["MnO"] / M["Mn"])
    Si, Mn = 100 * Si_kg / Wp, 100 * Mn_kg / Wp; C = c_saturation(T, Si, Mn)
    return dict(T_hm=T, T_slag=T + p["dT_slag"], C=C, Si=Si, Mn=Mn, Fe=100 - C - Si - Mn)


def _parts(res):
    return res["rings"] if res.get("dim") == "2D" else [res]


def rist_closure(res, T):
    """Rist lower-zone heat closure (%) of a shaft result if the hot metal leaves at T."""
    import bfrist
    P = res["P_used"]; f = combine([inflow(r) for r in _parts(res)])
    rr = dict(res); rr["hearth"] = comp_at(f, T)
    return bfrist.rist(rr, T_R=P.get("T_R", 1273.0), wall_share_lower=P.get("rist_wall_share", 0.5))["heat_closure"]


def solve_hearth_rist(res, T_fixed=None):
    """Hearth with the Rist method: the hot metal temperature closes the Rist heat balance of the lower zone
    (or is fixed, in Estimate mode); its composition follows from the slag-metal partition at that temperature."""
    import bfrist
    from scipy.optimize import brentq
    P = res["P_used"]; f = combine([inflow(r) for r in _parts(res)])
    note = ""
    if T_fixed is not None:
        T = float(T_fixed)
    else:
        g = lambda T: rist_closure(res, T)
        lo, hi = 1250.0, 2200.0
        glo, ghi = g(lo), g(hi)
        if glo * ghi < 0:
            T = brentq(g, lo, hi, xtol=0.05)
        else:
            T = lo if abs(glo) < abs(ghi) else hi
            note = "no temperature between 1250 and 2200 K closes the Rist heat balance"
    c = comp_at(f, T)
    rr = dict(res); rr["hearth"] = c
    Rr = bfrist.rist(rr, T_R=P.get("T_R", 1273.0), wall_share_lower=P.get("rist_wall_share", 0.5))
    Wp, Ws = f["Wp"], f["Ws"]
    CO = f["nFe_FeO"] + 2 * (c["Si"] / 100 * Wp - f["Si_shaft_kg"]) / M["Si"] + c["Mn"] / 100 * Wp / M["Mn"]
    slag_SiO2 = f["SiO2_kg"] - c["Si"] / 100 * Wp * M["SiO2"] / M["Si"]; slag_MnO = f["MnO_kg"] - c["Mn"] / 100 * Wp * M["MnO"] / M["Mn"]
    heat = {f"Rist: {k}": v / KCAL for k, v in Rr["q"].items()}
    return dict(c, t_in=f["t_in"], T_rw=f["T_rw"], CO_kmol=CO, heat=heat, heat_gained=Rr["heat_in"] / KCAL, Wp=Wp, Ws=Ws,
                slag_SiO2_pct=100 * slag_SiO2 / Ws, slag_MnO_pct=100 * slag_MnO / Ws, method="rist",
                rist_closure=Rr["heat_closure"], note=note)


def pig_from_hearth(h):
    """Pig iron composition (mass fractions) for the overall balance, from a hearth result."""
    return dict(C=h["C"] / 100, Si=h["Si"] / 100, Mn=h["Mn"] / 100, Fe=h["Fe"] / 100)


def hearth_table(h):
    """Rows (name, value) for the app and Excel."""
    rows = [("Heat balance method", "Rist (lower zone)" if h.get("method") == "rist" else "Paper (hearth pool)")]
    if h.get("note"):
        rows.append(("Note", h["note"]))
    rows += [("Hot metal temperature", f"{h['T_hm']:.0f} K"), ("Slag temperature", f"{h['T_slag']:.0f} K"),
            ("Hot metal Fe / C", f"{h['Fe']:.2f} / {h['C']:.2f} wt %"), ("Hot metal Si / Mn", f"{h['Si']:.2f} / {h['Mn']:.2f} wt %"),
            ("Slag SiO₂ / MnO", f"{h['slag_SiO2_pct']:.1f} / {h['slag_MnO_pct']:.2f} wt %"),
            ("Liquid arrives at", f"{h['t_in']:.0f} K"),
             (("Rist: heat into the lower zone" if h.get("method") == "rist" else "Heat gained near the raceway"),
              f"{h['heat_gained'] / 1e6:.2f} × 10⁶ kcal/hr")]
    rows += [(f"Heat: {k}", f"{v / 1e6:.2f} × 10⁶ kcal/hr") for k, v in h["heat"].items()]
    return rows


HEARTH_KEYS = ("eta_Si", "eta_Mn", "phi_rw")


def hearth_constants(P):
    """Hearth constants for the heat method of P: v5 "coupled" uses the constants stored in P (calibrated for v5),
    the v4 methods keep the v4 constants (DEFAULTS)."""
    if P.get("heat_method", "paper") == "coupled":
        return dict({k: P[k] for k in HEARTH_KEYS if k in P}, exchange="outlet")
    return {}


def hearth_for(P, res, mode="analyse"):
    """Hearth result for a shaft result (1-D, or 2-D with res["rings"]) with the heat method of P."""
    method = P.get("heat_method", "paper")
    if method == "rist":
        return solve_hearth_rist(res, T_fixed=P.get("T_hm_target", 1723.0) if mode == "estimate" else None)
    f = combine([inflow(r) for r in _parts(res)])
    h = solve_hearth(f, Q_hearth=P.get("Q_hearth"), **hearth_constants(P))
    h["method"] = method
    return h


def couple(P, h, relax=1.0):
    """Feed the hearth result back to the shaft: pig composition (overall balance), hearth CO into the bosh gas and,
    with the coupled method, the hearth gas temperature and the heat taken from the raceway gas.
    Returns the largest relative change (to decide if the shaft must be solved again)."""
    new = pig_from_hearth(h)
    change = max(abs(new[k] - P["pig"][k]) * 100 for k in new)
    old_CO, old_Q = P.get("hearth_CO", 0.0), P.get("hearth_Qrw", 0.0)
    P["pig"] = dict(P["pig"], **new); P["t_pig"], P["t_slag"] = h["T_hm"], h["T_slag"]
    P["hearth_CO"] = old_CO + relax * (h["CO_kmol"] - old_CO)
    dCO = abs(h["CO_kmol"] - old_CO) / max(abs(h["CO_kmol"]), 1.0)
    if P.get("heat_method") == "coupled":
        P["hearth_T"] = h["T_hm"]
        P["hearth_Qrw"] = old_Q + relax * (h["heat_gained"] - old_Q)
        dCO = max(dCO, abs(h["heat_gained"] - old_Q) / max(abs(h["heat_gained"]), 1.0))
    if dCO > 0.03:
        change = max(change, 1.0)          # the bosh gas changed: the shaft must be solved again
    return change


def solve_1d_with_hearth(P, mode="analyse", init=None, max_outer=6, tol=0.02, verbose=False, **solver):
    """1-D shaft model + hearth pool, with the outer loop on what the hearth feeds back to the shaft
    (pig composition; hearth CO; with the coupled method also the heat the liquid takes from the raceway gas)."""
    import bfmodel as m
    P = dict(P); res = init; h = None
    solver = dict(solver); solver.setdefault("verbose", verbose)
    method = P.get("heat_method", "paper")
    if mode == "estimate" and P.get("hearth", True):
        T_t = float(P.get("T_hm_target", 1723.0))
        if method == "rist":           # ore found so that the Rist heat balance closes at the target T
            solver["residual"] = lambda r: -rist_closure(r, T_t) / 100.0
            solver.setdefault("tol_fs", 2e-3)
        elif method == "coupled":      # ore found so that the hearth gives the target hot metal temperature
            def coupled_residual(r):
                # the hearth feedback (gas heat, hearth CO, pig composition) is updated at every step of the charge
                # search, so the search and the coupling converge together (much faster than an outer loop around it)
                h = hearth_for(P, r, mode)
                couple(P, h, relax=0.7)
                return (T_t - h["T_hm"]) / 100.0
            solver["residual"] = coupled_residual
            solver.setdefault("tol_fs", 0.04)        # = 4 K (the shaft solver itself is good to a few K)
            solver.setdefault("search", "secant"); solver.setdefault("slope0", 8.0)   # ~ 80 K per 10 % ore
    hist = []
    for it in range(max_outer):
        res = m.solve(P, mode=mode, init=res, **solver)
        if res.get("stopped") or not P.get("hearth", True):
            break
        h = hearth_for(P, res, mode)
        change = couple(P, h, relax=0.7 if method == "coupled" else 1.0)
        hist.append(dict(step=it, T_hm=h["T_hm"], Si=h["Si"], CO=h["CO_kmol"], Q_rw=h.get("heat_gained", 0.0), change=change))
        if verbose:
            print(f"  outer {it}: hot metal {h['T_hm']:.0f} K, Si {h['Si']:.2f} %, hearth CO {h['CO_kmol']:.0f} kmol/hr")
        if mode == "estimate":         # keep the charge found as the start of the next step
            solver["ore_scale"] = res["P_used"]["W_ore"] / P["ref"]["W_ore"]; solver["W_coke"] = res["P_used"]["W_coke"]
        if change < tol:
            break
    if h is not None:
        res["hearth"] = h
        res["hearth_loop"] = hist
    return res


def calibrate_hearth(P, T_hm=None, Si=None, Mn=None, max_steps=6, verbose=True, report=None, **solver):
    """v5: set the three hearth constants (eta_Si, eta_Mn, phi_rw) so that the coupled model gives the plant hot metal
    (temperature, Si, Mn) for the charge of P (mode analyse). With the shaft result fixed the three constants follow in
    closed form; the shaft is then solved again with the new hearth feedback, until both agree.
    Returns (constants, result)."""
    P = dict(P); P["heat_method"] = "coupled"
    T_hm = T_hm or P.get("t_pig", 1723.0); Si = Si if Si is not None else 100 * P["pig"]["Si"]
    Mn = Mn if Mn is not None else 100 * P["pig"]["Mn"]
    res = None; consts = {k: P[k] for k in HEARTH_KEYS}
    for step in range(max_steps):
        res = solve_1d_with_hearth(P, "analyse", init=res, **solver)   # same outer loop as a normal run
        f = combine([inflow(r) for r in _parts(res)])
        Wp, Ws = f["Wp"], f["Ws"]; p = dict(DEFAULTS, **consts)
        K = lambda dH: np.exp(-dH / (R * T_hm))
        Si_kg, Mn_kg = Si / 100 * Wp, Mn / 100 * Wp
        L_Si = Si_kg * Ws / (Wp * (f["SiO2_kg"] - Si_kg * M["SiO2"] / M["Si"]))
        L_Mn = Mn_kg * Ws / (Wp * (f["MnO_kg"] - Mn_kg * M["MnO"] / M["Mn"]))
        new = dict(eta_Si=L_Si / K(p["dH_Si"]), eta_Mn=L_Mn / K(p["dH_Mn"]))
        # energy at T_hm with these Si, Mn -> phi
        cpF = Wp * p["cp_metal"] + Ws * p["cp_slag"]
        # heats needed at T_hm with the target Si and Mn
        C = c_saturation(T_hm, Si, Mn)
        need = (P.get("Q_hearth", p["Q_hearth"]) + f["nFe_FeO"] * p["dH_FeO"] / KCAL
                + (Si_kg - f["Si_shaft_kg"]) / M["Si"] * p["dH_Si"] / KCAL + Mn_kg / M["Mn"] * p["dH_Mn"] / KCAL
                + C / 100 * Wp / M["C"] * p["dH_C"] / KCAL + Ws * p["cp_slag"] * p["dT_slag"])
        new["phi_rw"] = ((T_hm - f["t_in"]) * cpF + need) / (cpF * (f["T_rw"] - T_hm))     # outlet form (coupled)
        h = res["hearth"]
        msg = (f"calibration step {step + 1}: model {h['T_hm']:.1f} K, Si {h['Si']:.3f}, Mn {h['Mn']:.3f} % -> "
               f"eta_Si {new['eta_Si']:.4g}, eta_Mn {new['eta_Mn']:.4g}, phi {new['phi_rw']:.4f}")
        if verbose:
            print("  " + msg)
        if report is not None and report(msg) is False:
            break
        done = abs(h["T_hm"] - T_hm) < 2.0 and abs(h["Si"] - Si) < 0.02 and abs(h["Mn"] - Mn) < 0.02
        consts = new; P.update(new)
        if done:
            break
    return consts, res
