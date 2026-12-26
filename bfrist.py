"""Rist operating diagram and the Rist heat balance of the lower (elaboration) zone, from a model result.

x = O/C of the gas (carbon only; oxygen taken by H2 is removed from the burden), y = O/Fe.  Per mole of Fe (kmol/kmol):
  E (0, -(y_b + y_f))   oxygen from the blast (y_b) and from SiO2/MnO reduced (y_f)
  A (x_A, y_A)          top gas (limestone CO2 removed) and the removable oxygen of the burden
  operating line slope  mu = (C gasified + H2) / Fe ;  at x = 1 it gives y_d = direct reduction O/Fe
  W (x_W, 1.05)         wustite/iron equilibrium at the reserve zone temperature T_R (chemical limit)
  P (x_P, y_P)          heat balance point of the zone below T_R (Rist):   y_b a = y_d b + c
                        a = heat per O of blast (C -> CO + hot blast - gas leaving at T_R)
                        b = heat per O of direct reduction (FeO + C -> Fe + CO, CO leaving at T_R)
                        c = other needs per Fe (Si, Mn, hot metal, slag, losses, moisture, C dissolved - solids in at T_R)
  x_P = b/(a+b),  y_P = -(c + a y_f)/(a+b).  Every operating line that closes the lower-zone heat balance passes P.
  The line through W and P is the ideal operation (minimum reductant).
"""
import numpy as np
import bfmodel as m
import bfbalance as bb

KCAL = 4.184


def rist(res, T_R=1273.0, x_W=None, wall_share_lower=0.5):
    P = res["P_used"]; g = bb._top_gas(res); h = res.get("hearth")
    parts = res["rings"] if res.get("dim") == "2D" else [res]
    Wp = sum(r["mb"]["Wp"] for r in parts)
    pig = dict(C=h["C"] / 100, Si=h["Si"] / 100, Mn=h["Mn"] / 100, Fe=h["Fe"] / 100) if h else P["pig"]
    T_hm = h["T_hm"] if h else P.get("t_pig", 1723.0); T_sl = h["T_slag"] if h else P.get("t_slag", 1753.0)
    nFe = Wp * pig["Fe"] / 55.85
    blast = 60 * P["Fb"]; O2b = (0.21 + P["O2_enrich"]) * blast / m.NM3; H2Ob = blast * P["Vb"] / 18000.0
    n_lime = P["W_lime"] / 100.09
    nSi = Wp * pig["Si"] / 28.09; nMn = Wp * pig["Mn"] / 54.94
    i_ = m.injectants(P)
    y_b = (2 * O2b + H2Ob + 2 * i_["O2"] + i_["H2O"]) / nFe          # + coal O and moisture (v6)
    y_f = (2 * nSi + nMn) / nFe
    # carbon-only Rist: top gas without limestone CO2; oxygen removed by hydrogen (H2O at the top) taken off the burden
    CO2p = g["CO2"] - n_lime
    x_A = (g["CO"] + 2 * CO2p) / (g["CO"] + CO2p)
    mu = (g["CO"] + CO2p) / nFe
    y_H = g["H2O"] / nFe
    # burden removable oxygen per Fe (from the analyses)
    fe3, fe2 = bb._fe_split(P["ore"]); mf3, mf2 = bb._fe_split(P["Mn_ore"]); df3, df2 = bb._fe_split(P["dust"])
    O_ox = (P["W_ore"] * (1.5 * fe3 + fe2) + P["W_Mn_ore"] * (1.5 * mf3 + mf2) - P["W_dust"] * (1.5 * df3 + df2)) / 55.85
    y_A_burden = O_ox / nFe - y_H
    y_A_line = -y_b - y_f + mu * x_A
    y_d = mu - y_b - y_f
    # ---- lower-zone heat terms, kJ per kmol O or per kmol Fe (enthalpies from 298 K)
    hg = lambda T: 29.3 * (T - 298) + 2.1e-3 * (T ** 2 - 298 ** 2)            # CO, N2, H2 (kJ/kmol), ~cp of diatomics
    H_blast = (blast * 0.336 * (P["Tb"] - 298) + H2Ob * m.NM3 * 0.41 * (P["Tb"] - 298)) * KCAL   # kJ/hr
    n_N2 = (0.79 - P["O2_enrich"]) * blast / m.NM3
    a = 110.5e3 + H_blast / (2 * O2b + H2Ob) - hg(T_R) * (1 + n_N2 / (2 * O2b + H2Ob))
    b = 155.6e3 + hg(T_R)
    H_hm = 280.0 * KCAL * (T_hm - 298) / (1773 - 298) * Wp                      # kJ/hr
    H_sl = 430.0 * KCAL * (T_sl - 298) / (1773 - 298) * res["Ws"]
    loss = (P.get("Q_hearth", 0.0) if h else 0.0) + wall_share_lower * P["Qw"]
    q = {"Si reduced (SiO2 + 2C)": nSi * 690e3, "Mn reduced (MnO + C)": nMn * 288e3,
         "hot metal enthalpy": H_hm, "slag enthalpy": H_sl, "heat losses (lower zone)": loss * KCAL,
         "moisture split (H2O + C)": H2Ob * 131.3e3, "C dissolved in iron": Wp * pig["C"] / 12.011 * 22.6e3,
         "solids entering at T_R (minus)": -nFe * (52 * (T_R - 298)) - res["Ws"] * 0.25 * KCAL * (T_R - 298)}
    c = sum(q.values()) / nFe
    # the Si/Mn CO formed below T_R also leaves at T_R
    c += y_f * hg(T_R)
    x_P = b / (a + b); y_P = -(c + a * y_f) / (a + b)
    if x_W is None:
        # FeO + CO = Fe + CO2 equilibrium at T_R: log10 K = 688/T - 0.90 (approx.)  ->  CO2/(CO+CO2) = K/(1+K)
        K = 10 ** (688.0 / T_R - 0.90); x_W = 1 + K / (1 + K)
    y_W = 1.05
    mu_min = (y_W - y_P) / (x_W - x_P)
    yd_min = mu_min * 1 + y_P - mu_min * x_P   # line through P at x=1
    heat_in = a * y_b * nFe; heat_out = (b * y_d + c) * nFe
    return dict(y_H=y_H, x_A=x_A, y_A=y_A_burden, y_A_line=y_A_line, y_b=y_b, y_f=y_f, mu=mu, y_d=y_d, x_W=x_W, y_W=y_W,
                x_P=x_P, y_P=y_P, mu_min=mu_min, yd_ideal=yd_min, a=a, b=b, c=c, q=q, nFe=nFe, T_R=T_R,
                heat_in=heat_in, heat_out=heat_out, heat_closure=100 * (heat_in - heat_out) / heat_in,
                line_at_xP=-y_b - y_f + mu * x_P,
                chem_eff=(y_A_line - (-y_b - y_f)) / max(1e-9, (y_W + 1.5 * 0) - (-y_b - y_f)))


def plot_rist(fig, res, R=None):
    import bfplots as bp
    R = R or rist(res)
    fig.clear(); bp.prep(fig); ax = fig.add_axes([0.07, 0.1, 0.55, 0.8]); TH = bp.TH
    xE, yE = 0.0, -R["y_b"] - R["y_f"]
    xs = np.array([0, max(R["x_A"], R["x_W"]) + 0.15])
    ax.plot(xs, yE + R["mu"] * xs, color="#D7301F", lw=2.2, label=f"model operating line (slope C/Fe = {R['mu']:.2f})")
    ax.plot(xs, R["y_P"] + R["mu_min"] * (xs - R["x_P"]), color="#1B9E77", lw=1.8, ls="--",
            label=f"ideal line through W and P (min. {R['mu_min']:.2f})")
    ax.axhline(0, color=TH["muted"], lw=0.8); ax.axvline(1, color=TH["muted"], lw=0.8, ls=":")
    ax.axhline(1.05, color=TH["muted"], lw=0.6, ls=":"); ax.axhline(1.5, color=TH["muted"], lw=0.6, ls=":")
    pts = [("A top gas / burden", R["x_A"], R["y_A"], "#D7301F"), ("E blast + Si, Mn", xE, yE, "#D7301F"),
           ("W wustite limit", R["x_W"], R["y_W"], "#1B9E77"), ("P heat balance", R["x_P"], R["y_P"], "#2E3440"),
           ("D direct reduction", 1.0, R["y_d"], "#F46D43")]
    for name, x, y, c in pts:
        ax.plot(x, y, "o", color=c, ms=7, zorder=5); ax.annotate(name, (x, y), (8, 6), textcoords="offset points", fontsize=8.5, color=TH["ink"])
    ax.set_xlim(0, 2.0); ax.set_ylim(yE - 0.15, 1.7)
    ax.set_xlabel("x = O / C of the gas"); ax.set_ylabel("y = O / Fe")
    ax.text(0.5, 1.53, "Fe₂O₃", fontsize=8, color=TH["muted"]); ax.text(0.5, 1.08, "FeO (Fe₀.₉₅O)", fontsize=8, color=TH["muted"])
    ax.legend(loc="lower right", fontsize=8.5); ax.set_title(f"Rist operating diagram (T_R = {R['T_R']:.0f} K)", fontweight="bold")
    t = fig.add_axes([0.66, 0.1, 0.32, 0.8]); t.axis("off")
    rows = [("Carbon C / Fe (model)", f"{R['mu']:.3f}"), ("Carbon C / Fe (Rist minimum)", f"{R['mu_min']:.3f}"),
            ("Blast oxygen y_b", f"{R['y_b']:.3f}"), ("Si, Mn oxygen y_f", f"{R['y_f']:.3f}"),
            ("Direct reduction y_d (model)", f"{R['y_d']:.3f}"), ("Direct reduction at ideal", f"{R['yd_ideal']:.3f}"),
            ("Top gas x_A", f"{R['x_A']:.3f}"), ("Burden O/Fe y_A", f"{R['y_A']:.3f}"), ("Line at x_A", f"{R['y_A_line']:.3f}"),
            ("W (x, y)", f"{R['x_W']:.3f}, {R['y_W']:.2f}"), ("P (x, y)", f"{R['x_P']:.3f}, {R['y_P']:.3f}"),
            ("Model line at x_P (should be y_P)", f"{R['line_at_xP']:.3f}"),
            ("Lower-zone heat in (MJ/t Fe)", f"{R['heat_in'] / R['nFe'] / 55.85:.0f}"),
            ("Lower-zone heat needed (MJ/t Fe)", f"{R['heat_out'] / R['nFe'] / 55.85:.0f}"),
            ("Heat closure (in − need)/in", f"{R['heat_closure']:+.1f} %")]
    for i, (k, v) in enumerate(rows):
        y = 0.97 - i * 0.062
        t.text(0.0, y, k, fontsize=9, color=TH["ink"]); t.text(1.0, y, v, fontsize=9, color=TH["ink"], ha="right", fontweight="bold")
