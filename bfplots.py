"""All plots of the app. Every function draws on a matplotlib Figure that it is given (so the same code works in the
window and in tests). Same colours and style as the notebooks."""
import numpy as np
import matplotlib
from matplotlib.ticker import MaxNLocator
import bfmodel as m

COL = dict(T="#D55E00", t="#0072B2", fs="#009E73", fl="#E69F00", x="#CC79A7", y="#56B4E9",
           w="#7F7F7F", v="#332288", F="#8C564B", P="#6A3D9A", rhob="#B8860B", rho="#117733", u="#1B7837",
           R1="#0072B2", R2="#D55E00", R3="#CC79A7", R4="#E69F00", R5="#009E73", R6="#56B4E9", R7="#332288", R8="#882255")
RUN_COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#332288", "#8C564B"]


LIGHT_TH = dict(bg="#FFFFFF", ink="#1B1F27", muted="#6B7280", grid="#E6E8EB", fill="#EEF2F8", fill2="#F2F3F5", outline="#555555",
                ref="#BBBBBB", zone="#9AA0A8", melt="#BDBDBD", danger="#B42318", accent="#2563EB", accent2="#9DB4E8")
DARK_TH = dict(bg="#1E1F22", ink="#E6E7E9", muted="#9AA0A8", grid="#2E3034", fill="#26303F", fill2="#2A2C30", outline="#A0A4AB",
               ref="#5C6068", zone="#6B7079", melt="#4A4D53", danger="#F87171", accent="#5B8DEF", accent2="#3B5180")
LIGHT_COL = dict(COL)
DARK_COL = dict(LIGHT_COL, T="#FF8A3D", t="#56B4E9", fs="#3DDC97", fl="#F5C04A", x="#E58FC2", y="#7DCFF5", w="#B0B0B0",
                v="#9D8CFF", F="#D9A07A", P="#B794F6", rhob="#E0B84A", rho="#5FD08A", u="#5FD08A", R1="#56B4E9", R2="#FF8A3D",
                R3="#E58FC2", R4="#F5C04A", R5="#3DDC97", R6="#7DCFF5", R7="#9D8CFF", R8="#F28CB1")
LIGHT_RUNS = list(RUN_COLORS)
DARK_RUNS = ["#56B4E9", "#FF8A3D", "#3DDC97", "#E58FC2", "#F5C04A", "#7DCFF5", "#9D8CFF", "#D9A07A"]
TH = dict(LIGHT_TH)
DARK = [False]


def set_theme(dark):
    """Switch every plot colour between the light and the dark theme (call before drawing)."""
    DARK[0] = bool(dark)
    TH.clear(); TH.update(DARK_TH if dark else LIGHT_TH)
    COL.clear(); COL.update(DARK_COL if dark else LIGHT_COL)
    RUN_COLORS[:] = DARK_RUNS if dark else LIGHT_RUNS
    matplotlib.rcParams.update({
        "figure.facecolor": TH["bg"], "axes.facecolor": TH["bg"], "savefig.facecolor": TH["bg"], "axes.edgecolor": TH["muted"],
        "axes.labelcolor": TH["ink"], "text.color": TH["ink"], "xtick.color": TH["muted"], "ytick.color": TH["muted"],
        "grid.color": TH["grid"], "legend.labelcolor": TH["ink"]})


class theme:
    """with theme(False): ...  draws in the light theme (used for saving PNGs for reports)."""
    def __init__(self, dark): self.dark = dark
    def __enter__(self): self.old = DARK[0]; set_theme(self.dark)
    def __exit__(self, *a): set_theme(self.old)


def prep(fig):
    fig.set_facecolor(TH["bg"])


def setup_style():
    from matplotlib import font_manager
    have = {f.name for f in font_manager.fontManager.ttflist}
    family = [f for f in ("Segoe UI", "Arial", "DejaVu Sans") if f in have] or ["sans-serif"]
    matplotlib.rcParams.update({
        "font.family": family, "font.size": 9, "axes.titlesize": 10,
        "axes.titleweight": "bold", "axes.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.linewidth": 0.6, "legend.fontsize": 8, "legend.frameon": False,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "figure.facecolor": "white", "savefig.dpi": 200,
        "savefig.bbox": "tight"})
    set_theme(DARK[0])


# ----------------------------------------------------------------------------- furnace shape
def outline(geo, n=300):
    zz = np.linspace(0, geo["H"], n)
    return zz, np.array([m.diameter(z, geo) for z in zz]) / 2


def draw_shape(ax, geo, ref_geo=None, labels=True):
    """Furnace outline (z down). ref_geo (grey) is drawn behind for comparison."""
    ax.clear(); prep(ax.figure); ax.set_facecolor(TH["bg"])
    if ref_geo is not None:
        zz, r = outline(ref_geo)
        ax.plot(r, zz, color=TH["ref"], lw=1.2, label="preset"); ax.plot(-r, zz, color=TH["ref"], lw=1.2)
    zz, r = outline(geo)
    ax.fill_betweenx(zz, -r, r, color=TH["fill"], lw=0)
    ax.plot(r, zz, color=TH["ink"], lw=1.6, label="this case"); ax.plot(-r, zz, color=TH["ink"], lw=1.6)
    for z in [geo["L_throat"], geo["z_belly_top"], geo["z_bosh_top"], geo["z_bosh_bottom"]]:
        if 0 < z < geo["H"]:
            d = m.diameter(z, geo) / 2; ax.plot([-d, d], [z, z], color=TH["zone"], lw=0.8, ls=(0, (4, 3)))
    if labels:
        for z, name in [(geo["z_belly_top"] / 2, "shaft"), (geo["z_belly_top"] + geo["L_belly"] / 2, "belly"),
                        (geo["z_bosh_top"] + geo["L_bosh"] / 2, "bosh")]:
            ax.text(0, z, name, ha="center", va="center", fontsize=8, color=TH["muted"])
        ax.text(0, -0.4, f"Ø {geo['D_throat']:.2f}", ha="center", va="bottom", fontsize=8)
        ax.text(geo["D_belly"] / 2 + 0.25, geo["z_belly_top"] + geo["L_belly"] / 2, f"Ø {geo['D_belly']:.2f}", ha="left",
                va="center", fontsize=8, color=TH["muted"])
        ax.text(0, geo["H"] + 0.4, f"Ø {geo['D_hearth']:.2f}", ha="center", va="top", fontsize=8)
    Rm = max(r.max(), outline(ref_geo)[1].max() if ref_geo else 0) + 2.6
    Hm = max(geo["H"], ref_geo["H"] if ref_geo else 0)
    ax.set_xlim(-Rm, Rm); ax.set_ylim(Hm + 1.6, -1.4); ax.set_aspect("equal")
    ax.set_ylabel("depth z (m)"); ax.set_xlabel("radius (m)"); ax.grid(False)
    if ref_geo is not None:
        ax.legend(loc="lower center", fontsize=7, ncol=2, bbox_to_anchor=(0.5, -0.02))


def _silhouette(ax, geo, res):
    zz, r = outline(geo, 200)
    ax.fill_betweenx(zz, -r, r, color=TH["fill2"], lw=0)
    ax.plot(r, zz, color=TH["outline"], lw=1.1); ax.plot(-r, zz, color=TH["outline"], lw=1.1)
    for z, name in [(geo["z_belly_top"] / 2, "shaft"), (geo["z_belly_top"] + geo["L_belly"] / 2, "belly"),
                    (geo["z_bosh_top"] + geo["L_bosh"] / 2, "bosh")]:
        ax.text(0, z, name, ha="center", va="center", fontsize=7.5, color=TH["outline"], rotation=90)
    if res is not None and res["z_melt"] < geo["H"]:
        ax.axhspan(res["z_melt"], min(res["z_melt_end"], geo["H"]), color=TH["melt"], alpha=0.5, lw=0)
    R = max(6.5, r.max() + 0.3); ax.set_xlim(-R, R); ax.set_ylim(geo["H"], 0); ax.axis("off")


def profile_axes(fig, geo, n, res=None, ratios=None, bottom=0.11):
    """Silhouette + n panels sharing the depth axis (z down)."""
    fig.clear(); prep(fig)
    gs = fig.add_gridspec(1, n + 1, width_ratios=[0.38] + (ratios or [1] * n), wspace=0.14, left=0.035, right=0.97,
                          top=0.88, bottom=bottom)
    ax0 = fig.add_subplot(gs[0]); _silhouette(ax0, geo, res)
    axes = [fig.add_subplot(gs[i + 1], sharey=ax0) for i in range(n)]
    for i, a in enumerate(axes):
        for z, name in [(geo["z_belly_top"], "belly"), (geo["z_bosh_top"], "bosh"), (geo["H"], "tuyere")]:
            a.axhline(z, color=TH["zone"], lw=0.7, ls=(0, (4, 3)), zorder=0)
            if i == n - 1:
                a.text(1.0, z, f" {name}", transform=a.get_yaxis_transform(), fontsize=7, color=TH["muted"], va="bottom")
        if res is not None and res["z_melt"] < geo["H"]:
            a.axhspan(res["z_melt"], min(res["z_melt_end"], geo["H"]), color=TH["melt"], alpha=0.3, lw=0, zorder=0)
        if i > 0:
            a.tick_params(labelleft=False)
    fig.text(0.008, 0.5, "depth z below stock line (m)", rotation=90, va="center", fontsize=9)
    return axes


def _title(fig, res, what):
    tag = f"  [{res['P_used'].get('model', '1967')} · {res.get('mode', 'analyse')}]"
    fig.suptitle(f"{res['P_used'].get('name', '')}{tag}: {what}", fontweight="bold", fontsize=11, y=0.985)


def plot_temperatures_gas(fig, res):
    geo = res["P_used"]["geo"]; Z = res["Z"]
    ax = profile_axes(fig, geo, 5, res, ratios=[1.2, 0.8, 1, 1, 1])
    ax[0].plot(res["T"], Z, color=COL["T"], label="T gas"); ax[0].plot(res["t"], Z, color=COL["t"], label="t solids")
    ax[0].set_xlabel("temperature (K)")
    dT = np.asarray(res["T"]) - np.asarray(res["t"])
    ax[4].plot(dT, Z, color=COL["T"], label="T − t"); ax[4].axvline(0, color=TH["muted"], lw=0.8)
    ax[4].fill_betweenx(Z, 0, dT, color=COL["T"], alpha=0.15, lw=0)
    ax[4].set_xlabel("gas − solid temperature (K)"); ax[4].set_xscale("symlog", linthresh=20)
    ax[1].plot(res["fs"], Z, color=COL["fs"], label="f_s ore"); ax[1].plot(res["fl"], Z, color=COL["fl"], label="f_l limestone")
    ax[1].set_xlabel("fraction reacted (–)"); ax[1].set_xlim(-0.02, 1.02)
    ax[2].plot(res["x"], Z, color=COL["x"], label="x CO"); ax[2].plot(res["y"], Z, color=COL["y"], label="y CO₂")
    ax[2].set_xlabel("mole fraction (–)")
    ax[3].plot(res["w"], Z, color=COL["w"], label="w H₂"); ax[3].plot(res["v"], Z, color=COL["v"], label="v H₂O")
    ax[3].set_xlabel("mole fraction (–)")
    for a in ax: a.legend(loc="best")
    _title(fig, res, "temperatures, reduction and gas composition")


def plot_flow(fig, res):
    geo = res["P_used"]["geo"]; Z = res["Z"]
    ax = profile_axes(fig, geo, 4, res)
    ax[0].plot(res["F"] / 1e5, Z, color=COL["F"]); ax[0].set_xlabel("gas flow F (10⁵ Nm³/hr)")
    ax[1].plot(res["P"] / 1e4, Z, color=COL["P"]); ax[1].set_xlabel("pressure p (10⁴ kgf/m²)")
    ax[2].plot(res["rhob"], Z, color=COL["rhob"]); ax[2].set_xlabel("solids bulk density ρ_b (kg/m³)")
    ax[3].plot(res["u_gas"], Z, color=COL["u"]); ax[3].set_xlabel("superficial gas velocity (m/s)")
    _title(fig, res, "gas flow, pressure, solids density and gas velocity")


def plot_rates(fig, res):
    geo = res["P_used"]["geo"]; Z = res["Z"]; v2 = bool(res["P_used"].get("wgs_rate") or res["P_used"].get("silica"))
    ax = profile_axes(fig, geo, 4 if v2 else 3, res)
    for k, lab in [("R1", "R1 ore + CO"), ("R2", "R2 C + CO₂"), ("R4", "R4 CaCO₃")]:
        ax[0].plot(res[k], Z, color=COL[k], label=lab)
    ax[1].plot(res["R3"], Z, color=COL["R3"], label="R3 molten FeO + C")
    if v2 and "R8" in res:
        ax[1].plot(np.asarray(res["R8"]) * 100, Z, color=COL.get("R8", "#882255"), label="R8 SiO₂ + 2C (× 100)")
    for k, lab in [("R5", "R5 ore + H₂"), ("R6", "R6 C + H₂O")]:
        ax[2].plot(res[k], Z, color=COL[k], label=lab)
    titles = ["CO reduction, solution-loss, limestone", "molten zone", "hydrogen reactions"]
    if v2 and "R7" in res:
        ax[3].plot(np.asarray(res["R7"]) * 1e3, Z, color=COL.get("R7", "#332288"), label="R7 CO + H₂O → CO₂ + H₂")
        titles.append("water gas shift (× 10⁻³)")
    for a, t in zip(ax, titles):
        a.set_title(t, fontsize=9); a.set_xlabel("rate (kmol / m³ bed / hr)"); a.legend(loc="best")
    if v2: ax[3].set_xlabel("rate (10⁻³ kmol / m³ bed / hr)")
    _title(fig, res, "reaction rates along the height")


BURDEN_COLS = dict(Fe2O3="#B5523B", Fe3O4="#4D4D4D", FeO="#C9A227", Fe="#7FA7C9")
BURDEN_LABELS = dict(Fe2O3="Fe₂O₃ hematite", Fe3O4="Fe₃O₄ magnetite", FeO="FeO wustite", Fe="Fe metal")


def draw_pellet(ax, fs, title=None):
    """One ore particle at reduction degree fs: layers Fe2O3 / Fe3O4 / FeO / Fe and the model's unreacted core (dashed)."""
    from matplotlib.patches import Circle
    L = m.pellet_layers(fs)
    for k, r_in, r_out in reversed(L["phases"]):
        ax.add_patch(Circle((0, 0), r_out, fc=BURDEN_COLS[k], ec=TH["bg"], lw=0.8))
    ax.add_patch(Circle((0, 0), max(L["core"], 1e-3), fc="none", ec=TH["ink"], lw=1.0, ls=(0, (3, 2))))
    ax.set_xlim(-1.08, 1.08); ax.set_ylim(-1.08, 1.08); ax.set_aspect("equal"); ax.axis("off")
    if title:
        ax.set_title(title, fontsize=7, color=TH["ink"], pad=1)


def plot_burden(fig, res, measured=None):
    """Iron-bearing burden along the height, for checking the unreacted shrinking core picture:
    (1) mass % of Fe2O3 / Fe3O4 / FeO / Fe, (2) amounts in t/hr, (3) reduction degree f_s, (4) one particle at five depths.
    measured: DataFrame from bfmodel.read_measured (optional) -> drawn as points, errors in the title of panel 1."""
    geo = res["P_used"]["geo"]; Z = res["Z"]; b = m.burden_composition(res); a = m.burden_amounts(res)
    zm = min(res["z_melt"], Z[-1]); keep = Z <= zm + 1e-9
    ax = profile_axes(fig, geo, 4, res, ratios=[1, 1, 0.8, 0.55], bottom=0.19)
    for k in m.BURDEN_PHASES:
        ax[0].plot(b[k][keep], Z[keep], color=BURDEN_COLS[k], lw=1.8, label=BURDEN_LABELS[k])
        ax[1].plot(a[k][keep], Z[keep], color=BURDEN_COLS[k], lw=1.8, label=BURDEN_LABELS[k])
    ax[0].plot(b["Fe_content"][keep], Z[keep], color=TH["ink"], lw=1.2, ls="--", label="Fe content (%)")
    ax[2].plot(res["fs"], Z, color=COL["fs"], lw=1.8, label="f_s model")
    ax[0].set_xlim(0, 100); ax[0].set_xlabel("mass % of the iron-bearing burden")
    ax[1].set_xlim(left=0); ax[1].set_xlabel("amount moving down (t/hr)")
    ax[2].set_xlim(0, 1); ax[2].set_xlabel("reduction degree f_s")
    ax[0].set_title("phases (model: one stage after another)", fontsize=8.5)
    ax[1].set_title("amounts", fontsize=8.5)
    ax[2].set_title("reduction degree", fontsize=8.5)
    if measured is not None and len(measured):
        for k in m.BURDEN_PHASES:
            if k in measured:
                d = measured[["z", k]].dropna()
                ax[0].scatter(d[k], d["z"], s=34, color=BURDEN_COLS[k], edgecolor=TH["bg"], lw=1.2, zorder=5)
        if "fs" in measured:
            d = measured[["z", "fs"]].dropna()
            ax[2].scatter(d["fs"], d["z"], s=34, color=COL["fs"], edgecolor=TH["bg"], lw=1.2, zorder=5, label="measured")
        ax[0].scatter([], [], s=34, color=TH["muted"], label="measured (points)")
        cmp_ = m.compare_measured(res, measured)
        if len(cmp_):
            txt = "  ".join(f"{r.quantity}: RMSE {r.RMSE:.3g}" for r in cmp_.itertuples())
            fig.text(0.5, 0.925, "model vs measured — " + txt, ha="center", fontsize=8, color=TH["muted"])
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(l), fontsize=8, frameon=False, bbox_to_anchor=(0.55, 0.0))
    ax[2].legend(loc="lower left", fontsize=7)
    # particles at five depths
    ax3 = ax[3]; ax3.set_xlim(0, 1); ax3.set_xticks([]); ax3.grid(False)
    ax3.set_title("one particle\n(dashed: core of R1)", fontsize=8.5)
    y0, y1 = ax3.get_ylim()
    for f in [0.12, 0.33, 0.54, 0.76, 0.99]:
        z = f * zm; i = int(np.argmin(abs(Z - z))); fs = float(res["fs"][i])
        yf = (y0 - Z[i]) / (y0 - y1)
        h = 0.13
        ins = ax3.inset_axes([0.05, min(max(yf - h / 2, 0.0), 1 - h), 0.9, h])
        draw_pellet(ins, fs, f"z {Z[i]:.1f} m, f_s {fs:.2f}")
    _title(fig, res, "burden composition along the height")


# ----------------------------------------------------------------------------- all in one (paper Figs. 6 and 7)
SCALE_POSITIONS = dict(T=(0.0, 1.0), rhob=(0.0, 0.909), f=(0.0, 0.451), P=(0.5, 0.955), w=(0.111, 0.566),
                       xy=(0.0, 0.909), F=(0.0, 0.909), v=(0.0, 0.227), rho=(0.181, 0.909))
SCALE_DATA = dict(T=["T", "t"], rhob=["rhob"], f=["fs", "fl"], P=["P"], w=["w"], xy=["x", "y"], F=["F"], v=["v"], rho=["rho_N"])


def nice_range(lo, hi):
    if hi - lo < 1e-12:
        hi = lo + max(abs(lo) * 0.1, 1e-3)
    t = MaxNLocator(5).tick_values(lo, hi)
    return float(t[0]), float(t[-1])


def plot_all_in_one(fig, res, ranges=None):
    fig.clear(); prep(fig)
    scales = {}
    for key, (n0, n1) in SCALE_POSITIONS.items():
        if ranges and key in ranges:
            v0, v1 = ranges[key]
        elif key == "f":
            v0, v1 = 0.0, 1.0
        else:
            d = np.concatenate([np.asarray(res[k]) for k in SCALE_DATA[key]]); v0, v1 = nice_range(d.min(), d.max())
        scales[key] = (v0, n0, v1, n1)
    left, bottom, width, height = 0.1, 0.44, 0.84, 0.47

    def to_n(key, val):
        v0, n0, v1, n1 = scales[key]; return n0 + (np.asarray(val) - v0) * (n1 - n0) / (v1 - v0)
    curves = [("T", "T", "T"), ("t", "T", "t"), ("fs", "f", "f_s"), ("fl", "f", "f_l"), ("x", "xy", "x"), ("y", "xy", "y"),
              ("w", "w", "w"), ("F", "F", "F"), ("rhob", "rhob", "ρ_b"), ("P", "P", "p"), ("rho_N", "rho", "ρ"), ("v", "v", "v")]
    ax = fig.add_axes([left, bottom, width, height])
    Z = res["Z"]
    for i, (var, sc, lab) in enumerate(curves):
        n = to_n(sc, res[var]); col = COL.get(var, COL["rho"])
        ax.plot(n, Z, color=col, lw=1.4)
        j = int(len(Z) * (0.05 + 0.075 * i)) % len(Z)
        if 0 <= n[j] <= 0.96:
            ax.text(n[j] + 0.01, Z[j], lab, color=col, fontsize=10, style="italic")
    if res["z_melt"] < Z[-1]:
        ax.axhspan(res["z_melt"], min(res["z_melt_end"], Z[-1]), color=TH["melt"], alpha=0.3, lw=0)
    ax.set_xlim(0, 1); ax.set_ylim(Z[-1], 0); ax.set_xticks([]); ax.set_ylabel("z (m)"); ax.grid(False)
    for s_ in ["top", "right"]: ax.spines[s_].set_visible(True)
    names = dict(T="T, t (K)", rhob="ρ_b (kg/m³ bed)", f="f_s, f_l", P="p (kgf/m²)", w="w", xy="x, y", F="F (Nm³/hr)", v="v")
    for k, key in enumerate(["T", "rhob", "f", "P", "w", "xy", "F", "v"]):
        v0, n0, v1, n1 = scales[key]
        r_ = fig.add_axes([left + width * n0, bottom - 0.047 * (k + 1), width * (n1 - n0), 1e-4])
        r_.set_xlim(v0, v1); r_.set_yticks([]); r_.grid(False); r_.xaxis.set_major_locator(MaxNLocator(5 if n1 - n0 > 0.35 else 3))
        for s_ in ["left", "right", "top"]: r_.spines[s_].set_visible(False)
        r_.tick_params(labelsize=7, length=3, pad=1)
        r_.text(1.02 if n1 < 0.8 else -0.01, 0, names[key], transform=r_.transAxes, fontsize=8.5,
                va="center" if n1 < 0.8 else "bottom", ha="left")
    v0, n0, v1, n1 = scales["rho"]
    r_ = fig.add_axes([left + width * n0, bottom + height, width * (n1 - n0), 1e-4])
    r_.set_xlim(v0, v1); r_.set_yticks([]); r_.xaxis.tick_top(); r_.grid(False); r_.tick_params(labelsize=7)
    for s_ in ["left", "right", "bottom"]: r_.spines[s_].set_visible(False)
    r_.set_title("ρ (kg/Nm³)", fontsize=8.5, fontweight="normal")
    fig.suptitle(f"{res['P_used'].get('name', '')}: all results in one frame (layout of the paper's Figs. 6 and 7)",
                 fontweight="bold", fontsize=11, y=0.995)


# ----------------------------------------------------------------------------- maps
def plot_maps(fig, res):
    fig.clear(); prep(fig)
    geo = res["P_used"]["geo"]
    items = [("T", "inferno", "gas temperature T (K)"), ("t", "inferno", "solid temperature t (K)"),
             ("fs", "viridis", "ore reduction f_s"), ("x", "magma", "CO fraction x")]
    zz, r = outline(geo, 300)
    for i, (key, cmap, lab) in enumerate(items):
        ax = fig.add_subplot(1, 4, i + 1)
        v = np.interp(zz, res["Z"], res[key])
        xx = np.linspace(-r.max(), r.max(), 120)
        img = np.repeat(v[:, None], len(xx), axis=1)
        mask = np.abs(xx)[None, :] > r[:, None]
        img = np.ma.array(img, mask=mask)
        im = ax.pcolormesh(xx, zz, img, cmap=cmap, shading="auto")
        ax.plot(r, zz, color=TH["outline"], lw=1); ax.plot(-r, zz, color=TH["outline"], lw=1)
        if res["z_melt"] < geo["H"]:
            d = m.diameter(res["z_melt"], geo) / 2; ax.plot([-d, d], [res["z_melt"]] * 2, color="white", lw=0.9, ls="--")
        ax.set_ylim(geo["H"], 0); ax.set_aspect("equal"); ax.grid(False); ax.set_title(lab, fontsize=9)
        ax.set_xlabel("radius (m)")
        if i == 0: ax.set_ylabel("depth z (m)")
        else: ax.tick_params(labelleft=False)
        fig.colorbar(im, ax=ax, shrink=0.7, pad=0.02)
    fig.suptitle(f"{res['P_used'].get('name', '')}: furnace maps (1-D model: values change only with height; "
                 f"dashed = melting level)", fontweight="bold", fontsize=10.5, y=0.99)
    fig.subplots_adjust(left=0.05, right=0.97, top=0.88, bottom=0.08, wspace=0.25)


# ----------------------------------------------------------------------------- summary and compare
def plot_summary(fig, res):
    geo = res["P_used"]["geo"]; Z = res["Z"]
    ax = profile_axes(fig, geo, 4, res)
    ax[0].plot(res["T"], Z, color=COL["T"], label="T gas"); ax[0].plot(res["t"], Z, color=COL["t"], label="t solids")
    ax[1].plot(res["fs"], Z, color=COL["fs"], label="f_s"); ax[1].plot(res["fl"], Z, color=COL["fl"], label="f_l")
    ax[2].plot(res["x"], Z, color=COL["x"], label="CO"); ax[2].plot(res["y"], Z, color=COL["y"], label="CO₂")
    ax[3].plot(res["P"] / 1e4, Z, color=COL["P"], label="p")
    for a, l in zip(ax, ["temperature (K)", "fraction reacted", "mole fraction", "p (10⁴ kgf/m²)"]):
        a.set_xlabel(l); a.legend(loc="best")
    _title(fig, res, "main profiles")


def plot_compare(fig, runs):
    """runs = list of (label, res). Each run gets its own colour; solid = gas / first variable, dashed = second."""
    if not runs:
        fig.clear(); prep(fig); fig.text(0.5, 0.5, "Tick two or more runs in the list to compare them.", ha="center", va="center", fontsize=11)
        return
    geo = runs[0][1]["P_used"]["geo"]
    ax = profile_axes(fig, geo, 4, None)
    Hmax = max(r["Z"][-1] for _, r in runs)
    for i, (lab, r) in enumerate(runs):
        c = RUN_COLORS[i % len(RUN_COLORS)]; Z = r["Z"]
        ax[0].plot(r["T"], Z, color=c, label=lab); ax[0].plot(r["t"], Z, color=c, ls="--")
        ax[1].plot(r["fs"], Z, color=c); ax[1].plot(r["fl"], Z, color=c, ls="--")
        ax[2].plot(r["x"], Z, color=c); ax[2].plot(r["y"], Z, color=c, ls="--")
        ax[3].plot(r["P"] / 1e4, Z, color=c)
    for a, l in zip(ax, ["T solid line, t dashed (K)", "f_s solid, f_l dashed", "x CO solid, y CO₂ dashed", "p (10⁴ kgf/m²)"]):
        a.set_xlabel(l)
    ax[0].set_ylim(Hmax, 0)
    ax[0].legend(loc="lower left", fontsize=7.5)
    fig.suptitle("Compare runs (furnace outline of the first run)", fontweight="bold", fontsize=11, y=0.985)


# ----------------------------------------------------------------------------- live progress
class LivePlots:
    """The three live charts of the Progress section. Call start() before a run and update() during it."""

    def __init__(self, fig):
        self.fig = fig

    def start(self, H, drift_tol, max_iter):
        f = self.fig; f.clear(); prep(f)
        gs = f.add_gridspec(1, 3, wspace=0.32, left=0.06, right=0.98, top=0.88, bottom=0.14)
        self.ax_p = f.add_subplot(gs[0]); self.ax_c = f.add_subplot(gs[1]); self.ax_t = f.add_subplot(gs[2])
        a = self.ax_p
        a.set_title("Live temperature profile"); a.set_xlabel("temperature (K)"); a.set_ylabel("depth z (m)")
        a.set_ylim(H, 0); a.set_xlim(300, 2400)
        self.old = [a.plot([], [], color=COL["T"], lw=1, alpha=al)[0] for al in (0.15, 0.3, 0.45)]
        self.lT, = a.plot([], [], color=COL["T"], lw=2, label="T gas")
        self.lt, = a.plot([], [], color=COL["t"], lw=2, label="t solids")
        self.melt = a.axhline(H + 10, color=TH["zone"], ls="--", lw=0.8)
        a.legend(loc="upper right")
        c = self.ax_c
        c.set_title("Convergence"); c.set_xlabel("sweep"); c.set_ylabel("mean change of T over the last sweeps (K)")
        c.set_yscale("log"); c.set_xlim(0, min(max_iter, 600)); c.set_ylim(drift_tol / 5, 2000)
        c.axhline(drift_tol, color=TH["danger"], ls="--", lw=1); c.text(0.98, drift_tol, " stop line", color=TH["danger"],
                                                                        transform=c.get_yaxis_transform(), ha="right", va="bottom", fontsize=8)
        self.lc_raw, = c.plot([], [], color=TH["accent2"], lw=0.8, label="change per sweep (max)")
        self.lc, = c.plot([], [], color=TH["accent"], lw=2, label="compared with earlier sweep")
        c.legend(loc="upper right")
        t = self.ax_t
        t.set_title("Top gas temperature T₀"); t.set_xlabel("sweep"); t.set_ylabel("T₀ (K)"); t.set_xlim(0, min(max_iter, 600))
        self.lT0, = t.plot([], [], color=COL["T"], lw=2)
        self.dot, = t.plot([], [], "o", color=COL["T"])
        self.prev = []; self.hist = []; self.max_iter = max_iter

    def update(self, Z, T, t, hist, z_melt):
        """hist = list of history rows (dicts) so far."""
        self.prev.append(np.asarray(T).copy()); self.prev = self.prev[-4:]
        for line, old in zip(self.old, self.prev[:-1][-3:]):
            line.set_data(old, Z)
        self.lT.set_data(T, Z); self.lt.set_data(t, Z)
        self.melt.set_ydata([z_melt, z_melt])
        sw = np.array([h["sweep"] for h in hist])
        ch = np.array([h["change_T"] for h in hist])
        dr = np.array([h.get("drift", np.inf) for h in hist])
        T0 = np.array([h["T0"] for h in hist])
        self.lc_raw.set_data(sw, np.clip(ch, 1e-3, None))
        ok = np.isfinite(dr); self.lc.set_data(sw[ok], np.clip(dr[ok], 1e-3, None))
        self.lT0.set_data(sw, T0); self.dot.set_data(sw[-1:], T0[-1:])
        xmax = max(100, int(sw[-1] * 1.25) + 10)
        self.ax_c.set_xlim(0, xmax); self.ax_t.set_xlim(0, xmax)
        lo, hi = np.percentile(T0[len(T0) // 5:], [0, 100]) if len(T0) > 5 else (T0.min(), T0.max())
        pad = max(5.0, 0.15 * (hi - lo)); self.ax_t.set_ylim(lo - pad, hi + pad)
        self.ax_p.set_xlim(250, max(2400, float(np.max(T)) + 100))


# ----------------------------------------------------------------------------- 2-D results (ring model, bf2d.py)
def _ring_image(res, key, zz, xx, geo):
    """Image (z, x) of one quantity of the ring model, interpolated smoothly between the ring centres."""
    R = np.array([m.diameter(z, geo) / 2 for z in zz])
    rm = np.asarray(res["r_mid"])
    V = np.array([np.interp(zz, r["Z"], r[key]) for r in res["rings"]])       # (ring, z)
    img = np.full((len(zz), len(xx)), np.nan)
    for i in range(len(zz)):
        rel = np.abs(xx) / max(R[i], 1e-9)
        inside = rel <= 1.0
        img[i, inside] = np.interp(rel[inside], rm, V[:, i])
    return np.ma.masked_invalid(img)


def cohesive_bounds(res):
    """Per ring: depth where softening starts (solid t = t_soften), where melting starts and where it ends (m)."""
    P = res["P_used"]; H = P["geo"]["H"]; ts = float(P.get("t_soften", 1373.0))
    soft, m1, m2 = [], [], []
    for r in res["rings"]:
        t = np.maximum.accumulate(np.asarray(r["t"]))
        soft.append(float(np.interp(ts, t, r["Z"])) if t[-1] > ts else H)
        m1.append(min(float(r["z_melt"]), H)); m2.append(min(float(r["z_melt_end"]), H))
    return np.array(soft), np.array(m1), np.array(m2), ts


def _mirror(xr, z):
    return np.concatenate([-xr[::-1], xr]), np.concatenate([z[::-1], z])


def cohesive_line(res, geo):
    """(x, z) of the line where melting starts (mirrored) - kept for older callers."""
    _, m1, _, _ = cohesive_bounds(res)
    xr = np.array([res["r_mid"][k] * m.diameter(z, geo) / 2 for k, z in enumerate(m1)])
    return _mirror(xr, m1)


def _cz_polygon(res, geo):
    """Closed (x, z) outline of the cohesive zone (softening line on top, end of melting below), with wall points."""
    soft, m1, m2, _ = cohesive_bounds(res)
    rm = np.concatenate([[0.0], res["r_mid"], [1.0]])
    up = np.concatenate([[soft[0]], soft, [soft[-1]]]); lo = np.concatenate([[m2[0]], m2, [m2[-1]]])
    xu = rm * np.array([m.diameter(z, geo) / 2 for z in up]); xl = rm * np.array([m.diameter(z, geo) / 2 for z in lo])
    XU, ZU = _mirror(xu, up); XL, ZL = _mirror(xl, lo)
    return np.concatenate([XU, XL[::-1]]), np.concatenate([ZU, ZL[::-1]])


ISO_COL = "#3FD8FF"      # isotherms: cyan, visible on both the dark and the bright end of "inferno"
CZ_COL = "#9BFF3D"       # cohesive zone outline: bright green
FS_COL = "white"         # lines of equal ore reduction on "viridis"


def _iso(ax, xx, zz, img, levels, fmt, color=ISO_COL, label_every=1, lw=0.9):
    import matplotlib.patheffects as pe
    lev = [l for l in levels if float(img.min()) < l < float(img.max())]
    if lev:
        cs = ax.contour(xx, zz, img, levels=lev, colors=color, linewidths=lw)
        if color == FS_COL:
            cs.set(path_effects=[pe.withStroke(linewidth=lw + 1.2, foreground="black")])
        ax.clabel(cs, levels=lev[::label_every], fmt=fmt, fontsize=7, inline=True, inline_spacing=3)


def plot_2d(fig, res):
    """2-D result: three r-z maps (gas T, solid t, ore reduction) on top; below a zoom of the cohesive zone and
    three profiles along the radius. Isotherms cyan, cohesive zone green, few labels."""
    from matplotlib.lines import Line2D
    fig.clear(); prep(fig)
    geo = res["P_used"]["geo"]; H = geo["H"]
    gs = fig.add_gridspec(2, 4, height_ratios=[1.6, 1.0], wspace=0.30, hspace=0.30,
                          left=0.05, right=0.985, top=0.90, bottom=0.06)
    zz, r = outline(geo, 360); xx = np.linspace(-r.max(), r.max(), 281)
    cx, cz = _cz_polygon(res, geo); lx, lz = cohesive_line(res, geo)
    soft, m1, m2, ts = cohesive_bounds(res)
    maps = [("T", "inferno", "gas temperature T (K)", list(range(600, 2400, 200)), "%d", ISO_COL),
            ("t", "inferno", "solid temperature t (K)", list(range(600, 2400, 200)), "%d", ISO_COL),
            ("fs", "viridis", "ore reduction f_s (–)", [0.2, 0.4, 0.6, 0.8, 0.95], "%.2g", FS_COL)]
    top = [gs[0, 0], gs[0, 1], gs[0, 2]]; rings = res["rings"]
    for i, (key, cmap, lab, lev, fmt, col) in enumerate(maps):
        ax = fig.add_subplot(top[i])
        if res.get("grid") is not None:                          # v8.3: grid model -> drawn on its mesh, cell by cell
            im = _mesh_map(ax, res, np.array([rr[key] for rr in rings]), cmap, lev, fmt, col)
        else:
            img = _ring_image(res, key, zz, xx, geo)
            im = ax.pcolormesh(xx, zz, img, cmap=cmap, shading="auto", rasterized=True)
            _iso(ax, xx, zz, img, lev, fmt, col)
        ax.plot(r, zz, color=TH["outline"], lw=1); ax.plot(-r, zz, color=TH["outline"], lw=1)
        ax.plot(cx, cz, color=CZ_COL, lw=1.6)
        hb = _hearth_2d(ax, res, im, key)
        ax.set_ylim(hb + 0.2, 0); ax.set_aspect("equal"); ax.grid(False); ax.set_title(lab, fontsize=10)
        ax.set_xlabel("radius (m)")
        if i == 0: ax.set_ylabel("depth below stock line (m)")
        else: ax.tick_params(labelleft=False)
        cb = fig.colorbar(im, ax=ax, shrink=0.75, pad=0.02); cb.ax.tick_params(labelsize=7.5)
    # zoom on the cohesive zone (top right, full height of the first row)
    ax = fig.add_subplot(gs[0, 3])
    z0 = max(0.0, min(soft.min(), m1.min()) - 2.5)
    zz2 = np.linspace(z0, H, 320); r2 = np.array([m.diameter(z, geo) / 2 for z in zz2]); xx2 = np.linspace(-r2.max(), r2.max(), 321)
    if res.get("grid") is not None:
        im = _mesh_map(ax, res, np.array([rr["t"] for rr in rings]), "inferno", list(range(1000, 2300, 100)), "%d", ISO_COL, every=2)
    else:
        img = _ring_image(res, "t", zz2, xx2, geo)
        im = ax.pcolormesh(xx2, zz2, img, cmap="inferno", shading="auto", rasterized=True)
        _iso(ax, xx2, zz2, img, list(range(1000, 2300, 100)), "%d", label_every=2)
    ax.fill(cx, cz, facecolor=(0.6, 1.0, 0.24, 0.12), edgecolor=CZ_COL, lw=2.0)
    ax.plot(lx, lz, color=CZ_COL, lw=1.2, ls="--")
    ax.plot(r2, zz2, color=TH["outline"], lw=1.2); ax.plot(-r2, zz2, color=TH["outline"], lw=1.2)
    hb = _hearth_2d(ax, res, im, "t")
    ax.set_ylim(hb + 0.2, z0); ax.set_aspect("auto"); ax.grid(False); ax.set_xlabel("radius (m)")
    ax.set_title("cohesive zone and hearth, zoom (solid t, stretched)", fontsize=10)
    cb = fig.colorbar(im, ax=ax, shrink=0.75, pad=0.02); cb.ax.tick_params(labelsize=7.5)
    # profiles along the radius
    rm = res["r_mid"]; rings = res["rings"]; sm = [m.summary(rr) for rr in rings]
    def small(pos, y, ylab, title, color):
        a = fig.add_subplot(pos)
        a.plot(rm, y, "o-", color=color, ms=4, lw=1.6); a.set_xlim(0, 1)
        a.set_xlabel("r / R  (0 = centre, 1 = wall)"); a.set_ylabel(ylab); a.set_title(title, fontsize=10)
        return a
    small(gs[1, 0], [x["top gas temperature T0 (K)"] for x in sm], "K", "top gas temperature", COL["T"])
    small(gs[1, 1], [100 * x["CO utilisation y0/(x0+y0)"] for x in sm], "%", "CO utilisation at the top", COL["y"])
    a = small(gs[1, 2], [float(rr["fs"][-1]) for rr in rings], "–", "ore reduction at the tuyeres", COL["fs"])
    a.set_ylim(min(0.5, a.get_ylim()[0]), 1.02)
    a = fig.add_subplot(gs[1, 3])
    a.fill_between(rm, soft, m2, color=CZ_COL, alpha=0.25, lw=0)
    a.plot(rm, soft, "o-", color="#3C8D0D", ms=4, label=f"softening ({ts:.0f} K)")
    a.plot(rm, m1, "s--", color=COL["T"], ms=4, label="melting starts")
    a.plot(rm, m2, "^-", color=TH["muted"], ms=4, label="melting ends")
    a.set_ylim(H + 0.3, max(0, soft.min() - 2)); a.set_xlim(0, 1); a.set_xlabel("r / R  (0 = centre, 1 = wall)")
    a.set_ylabel("depth (m)"); a.set_title("cohesive zone boundaries", fontsize=10); a.legend(fontsize=7.5, loc="upper right", framealpha=0.9)
    a.set_ylim(H + 0.3, max(0, soft.min() - 2.5))
    prof = {"uniform": "uniform burden", "centre coke": "more coke in the centre", "wall coke": "more coke at the wall",
            "charging": "burden from the charging program"}
    nz = len(rings[0]["Z"])
    kind = (f"2-D grid model (Yagi 1982), {len(rings)} columns" if res.get("method") == "yagi_grid" else f"2-D ring model, {len(rings)} rings")
    fig.suptitle(f"{res['P_used'].get('name', '')}: {kind} × {nz} height points, "
                 f"{prof.get(res['profile'], res['profile'])}", fontweight="bold", fontsize=11.5, y=0.99)
    handles = [Line2D([], [], color=ISO_COL, lw=1.2, label="isotherms (every 200 K; zoom every 100 K)"),
               Line2D([], [], color=FS_COL, lw=1.2, label="equal ore reduction f_s",
                      path_effects=[__import__("matplotlib.patheffects", fromlist=["x"]).withStroke(linewidth=2.4, foreground="black")]),
               Line2D([], [], color=CZ_COL, lw=2, label=f"cohesive zone ({ts:.0f} K → end of melting)"),
               Line2D([], [], color=CZ_COL, lw=1.2, ls="--", label="melting starts")]
    fig.legend(handles=handles, loc="upper center", ncol=len(handles), fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, 0.965))


# ----------------------------------------------------------------------------- v8.4: the hearth below the 2-D maps
def _hearth_2d(ax, res, im=None, kind=None):
    """Draw the hearth under a 2-D map (to scale): coke bed, slag and hot metal of the hearth pool, the tuyeres.
    kind 'T' / 't': temperature map -> the hearth is coloured with the same colour scale (well-mixed pool: one
    temperature for the metal, one for the slag, the coke bed at the temperature of the dripping liquid).
    Otherwise neutral colours. Returns the new bottom depth."""
    from matplotlib.patches import Rectangle, Ellipse
    P = res["P_used"]; geo = P["geo"]; H = geo["H"]; hd = float(P.get("hearth_depth", 3.0)); ll = float(P.get("liquid_level", 1.5))
    Rh = geo["D_hearth"] / 2; h = res.get("hearth") or {}; slag = min(0.5, ll / 3)
    temp = kind in ("T", "t") and im is not None and h.get("T_hm") is not None
    col = (lambda v: im.cmap(im.norm(v))) if temp else None
    c_bed = col(h.get("t_in", h["T_hm"])) if temp else TH["fill2"]
    c_slag = col(h.get("T_slag", h["T_hm"])) if temp else "#E8C77A"
    c_met = col(h["T_hm"]) if temp else "#6F7A8B"
    ax.add_patch(Rectangle((-Rh, H), 2 * Rh, hd - ll, facecolor=c_bed, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((-Rh, H + hd - ll), 2 * Rh, slag, facecolor=c_slag, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((-Rh, H + hd - ll + slag), 2 * Rh, ll - slag, facecolor=c_met, edgecolor="none", zorder=1))
    yy = np.arange(H + 0.25, H + hd - ll - 0.1, 0.4); xs = np.arange(-Rh + 0.25, Rh - 0.1, 0.4)
    if len(yy) and len(xs):
        X, Y = np.meshgrid(xs, yy); ax.plot(X.ravel(), Y.ravel(), "o", ms=1.3, color=(0.2, 0.2, 0.2, 0.35), zorder=2)
    for zl in (H + hd - ll, H + hd - ll + slag):                    # coke bed | slag | hot metal
        ax.plot([-Rh, Rh], [zl, zl], color=(0, 0, 0, 0.45), lw=0.6, zorder=3)
    ax.plot([-Rh, -Rh, Rh, Rh], [H, H + hd, H + hd, H], color=TH["outline"], lw=1.2, zorder=3)
    ax.plot([-Rh - 0.6, Rh + 0.6], [H, H], color=TH["outline"], lw=0.6, ls=":", zorder=3)
    for sgn in (-1, 1):
        ax.add_patch(Ellipse((sgn * (Rh - 0.45), H), 0.9, 0.45, facecolor="#F4B98F", edgecolor="none", zorder=4))
        ax.plot([sgn * Rh, sgn * (Rh + 0.6)], [H, H], color=TH["outline"], lw=3, solid_capstyle="butt", zorder=4)
    if h.get("T_hm") is not None:
        lab = dict(fontsize=7, ha="center", va="center", zorder=5)
        txt = lambda v, d: "white" if (not temp or sum(im.cmap(im.norm(v))[:3]) < 1.6) else "black"
        ax.text(0, H + hd - ll + slag + (ll - slag) / 2, f"hot metal {h['T_hm']:.0f} K" if temp else
                f"hot metal  C {h['C']:.1f} · Si {h['Si']:.2f} %", color=txt(h["T_hm"], 0), **lab)
        ax.text(0, H + hd - ll + slag / 2, f"slag {h.get('T_slag', h['T_hm']):.0f} K" if temp else "slag",
                color=txt(h.get("T_slag", h["T_hm"]), 0) if temp else "black", **lab)
        ax.text(0, H + (hd - ll) / 2, "coke bed (hearth)", color=txt(h.get("t_in", h["T_hm"]), 0) if temp else TH["muted"], **lab)
    xl = ax.get_xlim(); ax.set_xlim(min(xl[0], -Rh - 0.8), max(xl[1], Rh + 0.8))
    return H + hd


# ----------------------------------------------------------------------------- v8.3: drawing on the grid mesh
MESH_COL = (1.0, 1.0, 1.0, 0.22)


def _mesh_lines(ax, res, every=8, color=None, lw=0.35):
    """The grid mesh: column borders (they follow the wall taper) and every `every`-th row of cells."""
    g = res["grid"]; geo = res["P_used"]["geo"]; Z = np.asarray(g["Z"]); e = np.asarray(g["edges"])
    R = np.array([m.diameter(z, geo) / 2 for z in Z]); c = color or MESH_COL
    for x in e[1:-1]:
        ax.plot(x * R, Z, color=c, lw=lw); ax.plot(-x * R, Z, color=c, lw=lw)
    ze = np.concatenate([[Z[0]], 0.5 * (Z[1:] + Z[:-1]), [Z[-1]]])
    for zz_ in ze[::every]:
        rr = m.diameter(zz_, geo) / 2; ax.plot([-rr, rr], [zz_, zz_], color=c, lw=lw)


def _mesh_map(ax, res, vals, cmap, lev=None, fmt="%d", col=None, every=8, mesh=True, vmin=None, vmax=None):
    """A quantity of the grid model drawn cell by cell on its mesh (no smoothing), with contour lines from the cell
    centres and the mesh on top."""
    g = res["grid"]; geo = res["P_used"]["geo"]; Z = np.asarray(g["Z"]); mid = np.asarray(g["r_mid"]); nr = len(mid)
    X, ZZ = _grid_mesh(res)
    im = ax.pcolormesh(X, ZZ, _mirror_cells(vals), cmap=cmap, shading="flat", rasterized=True, vmin=vmin, vmax=vmax)
    if lev:
        Xn = np.concatenate([-mid[::-1], mid])[None, :] * np.array([m.diameter(z, geo) / 2 for z in Z])[:, None]
        Zn = np.repeat(Z[:, None], 2 * nr, axis=1)
        _iso(ax, Xn, Zn, _mirror_cells(vals), lev, fmt, col or ISO_COL)
    if mesh:
        _mesh_lines(ax, res, every)
    return im


def _dead_outline(ax, res, color="white"):
    """Outline of the dead zone (deadman) cells."""
    g = res["grid"]; d = np.asarray(g.get("dead", np.zeros((1, 1)))).astype(float)
    if not d.any(): return
    X, ZZ = _grid_mesh(res); mid = np.asarray(g["r_mid"]); geo = res["P_used"]["geo"]; Z = np.asarray(g["Z"])
    Xn = np.concatenate([-mid[::-1], mid])[None, :] * np.array([m.diameter(z, geo) / 2 for z in Z])[:, None]
    ax.contour(Xn, np.repeat(Z[:, None], 2 * len(mid), axis=1), _mirror_cells(d), levels=[0.5], colors=color,
               linewidths=1.3, linestyles="--")


def plot_mesh_structure(fig, res):
    """v8.3 Yagi grid: the mesh and what each cell is (ore or coke layer, cohesive, dead zone), the solid flow
    (potential flow, stream tubes), the gas stream lines through the layers and a close-up of the gas velocity in
    the cells (zig-zag flow through ore and coke layers, Yagi 1982)."""
    from matplotlib.colors import ListedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig.clear(); prep(fig)
    g = res.get("grid")
    if g is None or "fo" not in g:
        fig.text(0.5, 0.5, "The mesh, the layers and the solid flow come from the 2-D grid model (Yagi 1982, v8.3).\n"
                 "Choose Model: 2-D grid, Yagi 1982 in the top bar and run again.", ha="center", va="center", fontsize=11)
        return
    geo = res["P_used"]["geo"]; H = geo["H"]; Z = np.asarray(g["Z"]); e = np.asarray(g["edges"]); mid = np.asarray(g["r_mid"])
    nr = len(mid); R = np.array([m.diameter(z, geo) / 2 for z in Z]); zz, r = outline(geo, 300)
    X, ZZ = _grid_mesh(res); Xs, Zs, psi = _streamfunction(res)
    gs = fig.add_gridspec(1, 5, wspace=0.30, left=0.04, right=0.99, top=0.88, bottom=0.14)
    def frame(ax, title, first=False, ylim=None):
        ax.plot(r, zz, color=TH["outline"], lw=1); ax.plot(-r, zz, color=TH["outline"], lw=1)
        hb = _hearth_2d(ax, res); ylim = ylim or (hb + 0.2, 0)
        ax.set_ylim(*ylim); ax.set_aspect("equal"); ax.grid(False); ax.set_title(title, fontsize=10); ax.set_xlabel("radius (m)")
        if first: ax.set_ylabel("depth below stock line (m)")
    # (a) mesh and what each cell is
    ax = fig.add_subplot(gs[0, 0])
    kind = np.clip(np.asarray(g["fo"]), 0, 1)                                  # 0 coke ... 1 ore
    cz = (np.asarray(g["fcz"]) > 0.3) | (np.asarray(g.get("f_soft", np.zeros_like(g["fcz"]))) > 0.5); dead = np.asarray(g["dead"])
    lay = np.where(dead, 3.0, np.where(cz & (kind > 0.5), 2.0, np.where(kind > 0.5, 1.0, 0.0)))
    cmap = ListedColormap(["#3a3a3a", "#b5651d", CZ_COL, "#8a8f98"])
    ax.pcolormesh(X, ZZ, _mirror_cells(lay), cmap=cmap, vmin=-0.5, vmax=3.5, shading="flat", rasterized=True)
    _mesh_lines(ax, res, every=4, color=(1, 1, 1, 0.28), lw=0.3)
    frame(ax, f"mesh {nr} × {len(Z)} cells: ore and coke layers", True)
    ax.legend(handles=[Patch(color="#b5651d", label="ore layer"), Patch(color="#3a3a3a", label="coke layer"),
                       Patch(color=CZ_COL, label="softened / cohesive ore"), Patch(color="#8a8f98", label="dead zone (coke)")],
              loc="upper center", fontsize=7.5, ncol=2, framealpha=0.9, bbox_to_anchor=(0.5, -0.07))
    # (b) solid flow
    ax = fig.add_subplot(gs[0, 1])
    Fs = np.asarray(g["Fs_node"]); A = np.asarray(g["A"])
    vs = np.where(dead, np.nan, Fs / np.maximum(A, 1e-9)); vs = vs / np.nanmean(vs)
    im = ax.pcolormesh(X, ZZ, _mirror_cells(vs), cmap="Blues", shading="flat", rasterized=True, vmin=0, vmax=np.nanpercentile(vs, 98))
    xt = np.asarray(g["xi_tubes"])
    for k in range(1, xt.shape[0] - 1):
        ax.plot(xt[k] * R, Z, color="#0b3d91", lw=0.9); ax.plot(-xt[k] * R, Z, color="#0b3d91", lw=0.9)
    _dead_outline(ax, res, "#555555")
    frame(ax, "solid flow: stream tubes (potential flow)")
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02); cb.set_label("solid descent speed / mean", fontsize=8); cb.ax.tick_params(labelsize=7.5)
    # (c) gas stream lines through the layers
    ax = fig.add_subplot(gs[0, 2])
    ax.pcolormesh(X, ZZ, _mirror_cells(kind), cmap=ListedColormap(["#d9d9d9", "#e8b98a"]), vmin=0, vmax=1, shading="flat", rasterized=True)
    ax.contour(Xs, Zs, psi, levels=np.linspace(0.05, 0.95, 19), colors="#c0392b", linewidths=0.7)
    _dead_outline(ax, res, "#555555")
    frame(ax, "gas stream lines (5 % of the gas per band)")
    # (d) close-up: gas velocity per cell through the layers
    ax = fig.add_subplot(gs[0, 3])
    uz, ur = _gas_velocity(res)
    z_a = max(0.0, float(np.min(res["P_used"]["geo"]["L_shaft"] * 0.45))); z_b = z_a + 3.0
    js = np.where((Z >= z_a) & (Z <= z_b))[0]
    ax.pcolormesh(X, ZZ, _mirror_cells(kind), cmap=ListedColormap(["#d9d9d9", "#e8b98a"]), vmin=0, vmax=1, shading="flat", rasterized=True)
    _mesh_lines(ax, res, every=1, color=(0, 0, 0, 0.12), lw=0.3)
    qx, qz, qu, qv = [], [], [], []
    for j in js[::2]:
        for k in range(nr):
            qx.append(mid[k] * R[j]); qz.append(Z[j]); qu.append(ur[k, j]); qv.append(-uz[k, j])
    qu, qv = np.array(qu), np.array(qv); nn = np.maximum(np.hypot(qu, qv), 1e-12)     # direction only (unit arrows)
    ang = np.degrees(np.arctan2(qu, -qv))
    ax.quiver(qx, qz, qu / nn, qv / nn, ang, cmap="coolwarm", clim=(-20, 20), angles="xy", scale_units="xy",
              scale=1.0 / max(0.9 * (e[1] - e[0]) * R[js].mean(), 1e-3), width=0.006, pivot="middle")
    ax.plot(r, zz, color=TH["outline"], lw=1)
    ax.set_xlim(0, float(R[js].max()) * 1.02); ax.set_ylim(z_b, z_a); ax.set_aspect("equal"); ax.grid(False)
    ax.set_title(f"close-up {z_a:.0f}–{z_b:.0f} m: gas direction in each cell", fontsize=10); ax.set_xlabel("radius (m)")
    # (e) gas direction arrows over the whole furnace, coloured by how much they lean (outward red, inward blue)
    ax = fig.add_subplot(gs[0, 4])
    ax.pcolormesh(X, ZZ, _mirror_cells(kind), cmap=ListedColormap(["#f4f4f4", "#f8e6d4"]), vmin=0, vmax=1, shading="flat", rasterized=True)
    angm = np.degrees(np.arctan2(ur, uz))                                    # + outward, - inward
    jstep = max(1, len(Z) // 24); kstep = max(1, nr // 10)
    L = 0.6 * jstep * float(Z[1] - Z[0])                                      # arrow length (m): 60 % of the row spacing
    qx, qz, qu, qv, qc = [], [], [], [], []
    for j in range(jstep // 2, len(Z) - 1, jstep):
        for k in range(kstep // 2, nr, kstep):
            if dead[k, j]: continue
            a_ = np.radians(angm[k, j])
            for sgn in (1, -1):
                qx.append(sgn * mid[k] * R[j]); qz.append(Z[j]); qu.append(sgn * np.sin(a_) * L); qv.append(-np.cos(a_) * L); qc.append(angm[k, j])
    from matplotlib.colors import LinearSegmentedColormap
    lean = LinearSegmentedColormap.from_list("lean", ["#1f4e9c", "#6d8fc7", "#4a4a4a", "#e08a7a", "#b2182b"])
    q = ax.quiver(qx, qz, qu, qv, np.clip(qc, -25, 25), cmap=lean, clim=(-25, 25), angles="xy", scale_units="xy", scale=1.0,
                  width=0.007, headwidth=3.0, headlength=2.6, headaxislength=2.3, pivot="middle")
    _dead_outline(ax, res, "#555555")
    frame(ax, "gas direction (arrows lean with the gas)")
    cb = fig.colorbar(q, ax=ax, shrink=0.6, pad=0.02); cb.set_label("degrees from vertical (red: to the wall, blue: to the centre)", fontsize=8)
    cb.ax.tick_params(labelsize=7.5)
    fig.suptitle(f"{res['P_used'].get('name', '')}: 2-D grid model after Yagi, Takeda & Omori (1982) — mesh, burden layers, "
                 f"solid flow and gas flow", fontweight="bold", fontsize=11.5, y=0.98)


# ----------------------------------------------------------------------------- v8.1: gas flow of the Yagi grid model
def _grid_mesh(res, nzc=None):
    """Cell corners (mirrored, both sides of the axis) of the r-z grid: X, Z of shape (N+1, 2 nr+1)."""
    g = res["grid"]; geo = res["P_used"]["geo"]; Z = np.asarray(g["Z"]); e = np.asarray(g["edges"])
    ze = np.concatenate([[Z[0]], 0.5 * (Z[1:] + Z[:-1]), [Z[-1]]])
    R = np.array([m.diameter(z, geo) / 2 for z in ze])
    xf = np.concatenate([-e[::-1], e[1:]])
    return xf[None, :] * R[:, None], np.repeat(ze[:, None], len(xf), axis=1)


def _mirror_cells(v):
    """(nr, N) cell values -> (N, 2 nr) for the mirrored mesh."""
    v = np.asarray(v); return np.concatenate([v[::-1], v], axis=0).T


def _streamfunction(res):
    """Share of the gas flowing up inside each column edge (0 at the axis, 1 at the wall), on the node heights:
    contours of it are the gas stream lines (each band between two lines carries the same share of the gas)."""
    g = res["grid"]; F = np.maximum(np.asarray(g["Fn"]), 0.0); Z = np.asarray(g["Z"]); e = np.asarray(g["edges"])
    psi = np.vstack([np.zeros(F.shape[1]), np.cumsum(F, axis=0)]) / np.maximum(F.sum(axis=0), 1e-9)   # (nr+1, N)
    geo = res["P_used"]["geo"]; R = np.array([m.diameter(z, geo) / 2 for z in Z])
    xf = np.concatenate([-e[::-1], e[1:]]); pf = np.concatenate([psi[::-1], psi[1:]], axis=0)
    return xf[None, :] * R[:, None], np.repeat(Z[:, None], len(xf), axis=1), pf.T


def _gas_velocity(res):
    """Actual gas velocity (m/s) at the cell centres: up (uz) and outward (ur)."""
    g = res["grid"]; rings = res["rings"]; Z = np.asarray(g["Z"]); h = float(Z[1] - Z[0]); e = np.asarray(g["edges"])
    geo = res["P_used"]["geo"]; R = np.array([m.diameter(z, geo) / 2 for z in Z])
    T = np.array([r["T"] for r in rings]); Pk = np.asarray(g["P"]); A = np.asarray(g["A"])
    fac = (T / 273.15) * (m.P_ATM / Pk) / 3600.0
    uz = np.asarray(g["Fn"]) / A * fac
    Fr = np.asarray(g["Frad"]); nr = len(rings)
    face = 2 * np.pi * e[1:-1, None] * R[None, :] * h
    q = Fr / face                                                         # Nm3/(m2 hr) through the column borders
    ur = np.zeros_like(uz)
    for i in range(nr):
        lo = q[i - 1] if i > 0 else 0.0; hi = q[i] if i < nr - 1 else 0.0
        ur[i] = 0.5 * (lo + hi) * fac[i]
    return uz, ur


def plot_gas_flow(fig, res):
    """v8.1 2-D grid model (Yagi 1982): pressure field and isobars, gas stream lines over the gas temperature, gas velocity
    with flow direction, CO utilisation; below: where the gas goes along the radius and the height."""
    from matplotlib.lines import Line2D
    fig.clear(); prep(fig)
    if res.get("grid") is None:
        fig.text(0.5, 0.5, "The gas flow field is calculated by the 2-D grid model (Yagi 1982).\n"
                 "Choose Model: 2-D grid (Yagi 1982) in the top bar and run again.", ha="center", va="center", fontsize=11)
        return
    g = res["grid"]; geo = res["P_used"]["geo"]; H = geo["H"]; rings = res["rings"]; nr = len(rings)
    Z = np.asarray(g["Z"]); e = np.asarray(g["edges"]); mid = np.asarray(g["r_mid"]); P0 = float(res["P_used"]["P0"])
    X, ZZ = _grid_mesh(res); Xs, Zs, psi = _streamfunction(res)
    zz, r = outline(geo, 300); cx, cz = _cz_polygon(res, geo)
    gs = fig.add_gridspec(2, 4, height_ratios=[1.7, 1.0], wspace=0.32, hspace=0.30, left=0.05, right=0.985, top=0.90, bottom=0.06)
    uz, ur = _gas_velocity(res); speed = np.hypot(uz, ur)
    T = np.array([rr["T"] for rr in rings]); eta = 100 * np.array([rr["y"] / np.maximum(rr["x"] + rr["y"], 1e-9) for rr in rings])
    levels = np.linspace(0.1, 0.9, 9)
    def frame(ax, title, first=False, im=None, kind=None):
        _mesh_lines(ax, res, every=8)
        if "dead" in g: _dead_outline(ax, res)
        ax.plot(r, zz, color=TH["outline"], lw=1); ax.plot(-r, zz, color=TH["outline"], lw=1)
        ax.plot(cx, cz, color=CZ_COL, lw=1.6)
        hb = _hearth_2d(ax, res, im, kind)
        ax.set_ylim(hb + 0.2, 0); ax.set_aspect("equal"); ax.grid(False); ax.set_title(title, fontsize=10)
        ax.set_xlabel("radius (m)")
        if first: ax.set_ylabel("depth below stock line (m)")
        else: ax.tick_params(labelleft=False)
    def bar(ax, im, label):
        cb = fig.colorbar(im, ax=ax, shrink=0.72, pad=0.02); cb.ax.tick_params(labelsize=7.5); cb.set_label(label, fontsize=8)
    def lines(ax, color="white", lw=0.8, alpha=0.9):
        ax.contour(Xs, Zs, psi, levels=levels, colors=color, linewidths=lw, alpha=alpha)
    # (a) pressure and isobars
    ax = fig.add_subplot(gs[0, 0]); dP = np.asarray(g["P"]) - P0
    im = ax.pcolormesh(X, ZZ, _mirror_cells(dP), cmap="cividis", shading="flat", rasterized=True)
    Xn = np.concatenate([-mid[::-1], mid])[None, :] * np.array([m.diameter(z, geo) / 2 for z in Z])[:, None]
    Zn = np.repeat(Z[:, None], 2 * nr, axis=1)
    step = 1000 if g["dp"] > 4000 else 500
    cs = ax.contour(Xn, Zn, _mirror_cells(dP), levels=np.arange(step, g["dp"], step), colors="white", linewidths=0.8)
    ax.clabel(cs, cs.levels[::2], fmt="%d", fontsize=7, inline=True)
    frame(ax, "pressure above the top (kgf/m²), isobars", True); bar(ax, im, "kgf/m²")
    # (b) gas temperature + stream lines
    ax = fig.add_subplot(gs[0, 1])
    im = ax.pcolormesh(X, ZZ, _mirror_cells(T), cmap="inferno", shading="flat", rasterized=True); lines(ax, ISO_COL, 0.9)
    frame(ax, "gas temperature and gas stream lines", im=im, kind="T"); bar(ax, im, "K")
    # (c) velocity with direction
    ax = fig.add_subplot(gs[0, 2])
    im = ax.pcolormesh(X, ZZ, _mirror_cells(speed), cmap="viridis", shading="flat", rasterized=True)
    js = np.arange(4, len(Z) - 2, max(1, len(Z) // 13)); ks = np.arange(0, nr, 2 if nr > 10 else 1)
    Rz = np.array([m.diameter(z, geo) / 2 for z in Z])
    qx, qz, qu, qv = [], [], [], []
    for j in js:
        for k in ks:
            n_ = np.hypot(uz[k, j], ur[k, j]) or 1.0
            for sgn in (1, -1):
                qx.append(sgn * mid[k] * Rz[j]); qz.append(Z[j]); qu.append(sgn * ur[k, j] / n_); qv.append(-uz[k, j] / n_)
    ax.quiver(qx, qz, qu, qv, color="white", angles="xy", scale_units="xy", scale=1.6, width=0.005, headwidth=4,
              headlength=4, pivot="middle", zorder=4)
    frame(ax, "gas velocity (m/s) and direction"); bar(ax, im, "m/s")
    # (d) CO utilisation + stream lines
    ax = fig.add_subplot(gs[0, 3])
    im = ax.pcolormesh(X, ZZ, _mirror_cells(eta), cmap="YlGnBu", shading="flat", rasterized=True); lines(ax, TH["outline"], 0.6, 0.7)
    frame(ax, "CO utilisation CO₂/(CO+CO₂)"); bar(ax, im, "%")
    # (e) gas flux along the radius at four heights
    a = fig.add_subplot(gs[1, 0]); A = np.asarray(g["A"]); flux = np.asarray(g["Fn"]) / A
    soft, m1, m2, ts = cohesive_bounds(res)
    picks = [("top", 0), ("middle of the shaft", len(Z) // 2), (f"above the cohesive zone ({soft.min() - 1:.0f} m)",
              int(np.searchsorted(Z, max(soft.min() - 1, 0)))), ("tuyere level", len(Z) - 1)]
    for (lab, j), col in zip(picks, RUN_COLORS):
        a.plot(mid, flux[:, j] / np.sum(flux[:, j] * res["area_share"]), "o-", ms=3, lw=1.6, color=col, label=lab)
    a.axhline(1, color=TH["muted"], lw=0.8, ls=":"); a.set_xlim(0, 1)
    a.set_xlabel("r / R  (0 = centre, 1 = wall)"); a.set_ylabel("gas flux / mean at that height"); a.legend(fontsize=7.5)
    a.set_title("where the gas goes, along the radius", fontsize=10)
    # (f) pressure along the height
    a = fig.add_subplot(gs[1, 1])
    for k, lab, col in ((0, "centre column", RUN_COLORS[0]), (nr // 2, "middle column", RUN_COLORS[1]), (nr - 1, "wall column", RUN_COLORS[2])):
        a.plot(dP[k], Z, lw=1.6, color=col, label=lab)
    a.set_ylim(H, 0); a.set_xlabel("pressure above the top (kgf/m²)"); a.set_ylabel("depth (m)"); a.legend(fontsize=7.5)
    a.axhspan(float(np.min(m1)), float(np.max(np.minimum(m2, H))), color=CZ_COL, alpha=0.18, lw=0)
    a.set_title("pressure along the height (green: melting band)", fontsize=10)
    # (g) sideways flow along the height
    a = fig.add_subplot(gs[1, 2]); h = float(Z[1] - Z[0]); Fr = np.asarray(g["Frad"])
    tot = np.asarray(g["Fn"]).sum(axis=0)
    a.fill_betweenx(Z, 0, 100 * np.sum(np.maximum(Fr, 0), axis=0) / tot / h, color=RUN_COLORS[1], alpha=0.55, lw=0, label="outward")
    a.fill_betweenx(Z, 0, -100 * np.sum(np.maximum(-Fr, 0), axis=0) / tot / h, color=RUN_COLORS[0], alpha=0.55, lw=0, label="inward")
    a.axvline(0, color=TH["muted"], lw=0.8); a.set_ylim(H, 0); a.legend(fontsize=7.5, loc="lower left")
    a.set_xlabel("gas crossing column borders (% of the gas per m)"); a.set_ylabel("depth (m)")
    a.set_title("sideways gas flow along the height", fontsize=10)
    # (h) entering vs leaving
    a = fig.add_subplot(gs[1, 3]); Fin = np.asarray(g["Fin"]); top = np.maximum(np.asarray(g["Fz"])[:, 0], 0)
    wbar = (e[1] - e[0]) * 0.42
    a.bar(mid - wbar / 2, 100 * Fin / Fin.sum(), width=wbar, color=RUN_COLORS[0], label="enters at the tuyere level")
    a.bar(mid + wbar / 2, 100 * top / top.sum(), width=wbar, color=RUN_COLORS[1], label="leaves at the top")
    a.set_xlim(0, 1); a.set_xlabel("r / R  (0 = centre, 1 = wall)"); a.set_ylabel("% of the gas"); a.legend(fontsize=7.5)
    a.set_title(f"gas per column: {100 * g['lateral']:.0f} % ends in another column", fontsize=10)
    fig.suptitle(f"{res['P_used'].get('name', '')}: 2-D grid model, gas flow after Yagi, Takeda & Omori (1982) — {nr} columns × "
                 f"{len(Z)} heights, pressure drop {g['dp']:.0f} kgf/m²", fontweight="bold", fontsize=11.5, y=0.99)
    handles = [Line2D([], [], color=ISO_COL, lw=1.2, label="gas stream lines (each band carries 10 % of the gas)"),
               Line2D([], [], color=CZ_COL, lw=2, label=f"cohesive zone ({ts:.0f} K → end of melting)")]
    fig.legend(handles=handles, loc="upper center", ncol=2, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, 0.965))


# ----------------------------------------------------------------------------- P&ID-style furnace and streams
def plot_schematic(fig, P, res=None, dim="1D"):
    """Furnace to scale with all input streams (left) and output streams (right), like a P&ID sheet."""
    fig.clear(); prep(fig)
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0]); ax.set_facecolor(TH["bg"]); ax.axis("off")
    geo = P["geo"]; H = geo["H"]; hd = float(P.get("hearth_depth", 3.0)); ll = float(P.get("liquid_level", 1.5))
    zz, r = outline(geo, 300)
    sol, gas, liq = ("#B08F6E" if DARK[0] else "#5C4E40"), ("#F0904A" if DARK[0] else "#B4561F"), TH["muted"]
    ink, mut = TH["ink"], TH["muted"]
    Rh = geo["D_hearth"] / 2
    # furnace
    ax.fill_betweenx(zz, -r, r, color=TH["fill"], lw=0, zorder=1)
    ax.plot(r, zz, color=ink, lw=1.8, zorder=3); ax.plot(-r, zz, color=ink, lw=1.8, zorder=3)
    ax.plot([-r[0], r[0]], [0, 0], color=ink, lw=0.8, ls=":", zorder=3)
    # hearth: coke bed, slag, hot metal
    ax.add_patch(matplotlib.patches.Rectangle((-Rh, H), 2 * Rh, hd, facecolor=TH["fill2"], edgecolor="none", zorder=1))
    yy = np.arange(H + 0.3, H + hd - ll, 0.45); xs = np.arange(-Rh + 0.3, Rh - 0.1, 0.45)
    if len(yy) and len(xs):
        X, Y = np.meshgrid(xs, yy); ax.plot(X.ravel(), Y.ravel(), "o", ms=1.6, color="#9C8F80", zorder=2)
    slag = min(0.5, ll / 3)
    ax.add_patch(matplotlib.patches.Rectangle((-Rh, H + hd - ll), 2 * Rh, slag, facecolor="#E8C77A", edgecolor="none", zorder=2))
    ax.add_patch(matplotlib.patches.Rectangle((-Rh, H + hd - ll + slag), 2 * Rh, ll - slag, facecolor="#6F7A8B", edgecolor="none", zorder=2))
    ax.plot([-Rh, -Rh, Rh, Rh], [H, H + hd, H + hd, H], color=ink, lw=1.8, zorder=3)
    for sgn in (-1, 1):
        ax.add_patch(matplotlib.patches.Ellipse((sgn * (Rh - 0.6), H), 1.2, 0.6, facecolor="#F4B98F", edgecolor="none", zorder=4))
        ax.plot([sgn * Rh, sgn * (Rh + 1.0)], [H, H], color=ink, lw=4, solid_capstyle="butt", zorder=4)
    # hopper
    ax.add_patch(matplotlib.patches.Polygon([(-2.0, -3.2), (2.0, -3.2), (1.0, -1.4), (-1.0, -1.4)], closed=True,
                                            facecolor=TH["fill"], edgecolor=ink, lw=1.4, zorder=3))
    ax.text(0, -3.5, "top charging", ha="center", va="bottom", fontsize=8, color=mut)
    # dimensions (right side, one chain) and diameters (inside)
    xd = r.max() + 1.6
    marks = [0, geo["z_belly_top"], geo["z_bosh_top"], geo["z_bosh_bottom"], H, H + hd]
    ax.plot([xd, xd], [0, H + hd], color=mut, lw=0.9)
    for z in marks:
        ax.plot([xd - 0.25, xd + 0.25], [z, z], color=mut, lw=0.9)
    for (z1, z2, lab) in [(0, geo["z_belly_top"], f"shaft {geo['L_shaft']:.1f} m"), (geo["z_belly_top"], geo["z_bosh_top"], f"belly {geo['L_belly']:.1f} m"),
                          (geo["z_bosh_top"], geo["z_bosh_bottom"], f"bosh {geo['L_bosh']:.1f} m"), (H, H + hd, f"hearth {hd:.1f} m")]:
        ax.text(xd + 0.4, (z1 + z2) / 2, lab, va="center", fontsize=8, color=ink)
    ax.text(xd + 0.4, H - 0.15, f"H = {H:.2f} m to tuyeres", va="bottom", fontsize=8, color=ink, fontweight="bold")
    for z, d in [(0.7, geo["D_throat"]), (geo["z_belly_top"] + geo["L_belly"] / 2, geo["D_belly"]), (H - 1.0, geo["D_hearth"])]:
        ax.annotate("", (-d / 2, z), (d / 2, z), arrowprops=dict(arrowstyle="<->", color=mut, lw=0.8))
        ax.text(0, z - 0.15, f"Ø {d:.1f} m", ha="center", va="bottom", fontsize=8, color=ink)
    ax.text(0, geo["z_belly_top"] / 2, "shaft", ha="center", fontsize=8, color=mut)
    # stream boxes
    def box(x, y, tag, name, kind, lines, col, ha="left"):
        txt = f"{tag} · {name}   [{kind}]\n" + "\n".join(lines)
        ax.text(x, y, txt, ha=ha, va="center", fontsize=7.6, color=ink, zorder=6, linespacing=1.35,
                bbox=dict(boxstyle="round,pad=0.45", facecolor=TH["bg"], edgecolor=col, lw=1.1))
    def arrow(p1, p2, col):
        ax.annotate("", p2, p1, arrowprops=dict(arrowstyle="-|>", color=col, lw=1.6, shrinkA=0, shrinkB=0), zorder=5)
    xl, xr = -r.max() - 13.5, r.max() + 6.2
    o, c = P["ore"], P["coke"]
    Fe2O3 = max(o["TFe"] - o["FeO"] * m.M["Fe"] / m.M["FeO"], 0) * m.M["Fe2O3"] / (2 * m.M["Fe"])
    burden = [("S1", "Iron ore", [f"{P['W_ore'] / 1e3:.1f} t/hr · {P['dp_ore'] * 1e3:.1f} mm",
                                 f"Fe₂O₃ {100 * Fe2O3:.1f} · FeO {100 * o['FeO']:.1f} · SiO₂ {100 * o['SiO2']:.1f} %"]),
              ("S2", "Coke", [f"{P['W_coke'] / 1e3:.1f} t/hr · {P['dc'] * 1e3:.0f} mm", f"C {100 * c['C']:.1f} · SiO₂ {100 * c.get('SiO2', 0):.1f} %"]),
              ("S3", "Limestone", [f"{P['W_lime'] / 1e3:.1f} t/hr · {P['dp_lime'] * 1e3:.0f} mm", f"CaO {100 * P['lime'].get('CaO', 0):.1f} %"]),
              ("S4", "Mn ore", [f"{P['W_Mn_ore'] / 1e3:.1f} t/hr", f"MnO {100 * P['Mn_ore'].get('MnO', 0):.1f} %"]),
              ("S5", "Scrap", [f"{P['W_metal_Fe'] / 1e3:.2f} t/hr", "metallic Fe"])]
    ys = np.linspace(-9.5, 1.5, len(burden))
    for (tag, name, lines), y in zip(burden, ys):
        box(xl, y, tag, name, "input", lines, sol)
        ax.plot([xl + 9.6, -5.0], [y, y], color=sol, lw=1.3, zorder=2)
    ax.plot([-5.0, -5.0], [ys[0], ys[-1]], color=sol, lw=1.3, zorder=2)
    arrow((-5.0, -2.3), (-1.7, -2.3), sol); arrow((0, -1.4), (0, -0.1), sol)
    blast = 60 * P["Fb"]
    box(xl, H - 2.2, "S6", "Blast", "input", [f"{blast:,.0f} Nm³/hr · {P['Tb']:.0f} K", f"humidity {P['Vb']:.1f} g/Nm³ · O₂ +{100 * P['O2_enrich']:.1f} %"], gas)
    if P.get("W_pci", 0.0) > 0:
        box(xl, H + 1.4, "S7", "Oil + coal (PCI)", "input", [f"oil {P['W_oil'] / 1e3:.1f} t/hr · coal {P['W_pci'] / 1e3:.1f} t/hr",
            f"{P.get('n_tuyeres', 24)} tuyeres × {1000 * P.get('d_tuyere', 0.17):.0f} mm"], gas)
    else:
        box(xl, H + 1.4, "S7", "Oil", "input", [f"{P['W_oil'] / 1e3:.1f} t/hr · {P['t_oil']:.0f} K", f"C {100 * P['beta_C_oil']:.0f} · H {100 * P['beta_H_oil']:.1f} %"], gas)
    xj = -Rh - 3.0
    ax.plot([xl + 9.6, xj], [H - 2.2, H - 2.2], color=gas, lw=1.3); ax.plot([xl + 9.6, xj], [H + 1.4, H + 1.4], color=gas, lw=1.3)
    ax.plot([xj, xj], [H - 2.2, H + 1.4], color=gas, lw=1.3); arrow((xj, H), (-Rh - 1.0, H), gas)
    # outputs
    calc = "calculated"
    if res is not None:
        rr = res; F0 = rr["F"][0]; T0 = rr["T"][0]
        top = [f"{F0:,.0f} Nm³/hr · {T0:.0f} K", f"CO {100 * rr['x'][0]:.1f} · CO₂ {100 * rr['y'][0]:.1f} · H₂ {100 * rr['w'][0]:.1f} %"]
        Wp = rr["mb"]["Wp"]; h = rr.get("hearth")
        hm = [f"{Wp / 1e3:.1f} t/hr · {h['T_hm']:.0f} K" if h else f"{Wp / 1e3:.1f} t/hr",
              (f"Fe {h['Fe']:.1f} · C {h['C']:.2f} · Si {h['Si']:.2f} · Mn {h['Mn']:.2f} %" if h else "composition: pig inputs")]
        sl = [f"{rr['Ws'] / 1e3:.1f} t/hr" + (f" · {h['T_slag']:.0f} K" if h else ""),
              (f"SiO₂ {h['slag_SiO2_pct']:.1f} · MnO {h['slag_MnO_pct']:.2f} %" if h else "from the slag balance")]
    else:
        top = ["run the model", "rate, T, CO, CO₂, H₂"]; hm = ["run the model", "rate, T, C, Si, Mn"]; sl = ["run the model", "rate, T, SiO₂"]
    xo = r[0] * 0.75
    ax.plot([xo, xo], [0, -5.6], color=gas, lw=1.3); arrow((xo, -5.6), (xr, -5.6), gas)
    arrow((xo, -2.6), (xr, -2.6), gas)
    box(xr, -5.6, "S8", "Top gas", calc, top, gas)
    box(xr, -2.6, "S9", "Dust", calc, [f"{P['W_dust'] / 1e3:.2f} t/hr ({1e3 * P.get('dust_ratio', 0):.1f} kg/t charge)",
                                        f"T.Fe {100 * P['dust']['TFe']:.1f} · C {100 * P['dust']['C']:.1f} %"], gas)
    ys_ = H + hd - ll + slag / 2; ym = H + hd - 0.5
    arrow((Rh, ys_), (xr, ys_), liq)
    xk = xr - 1.6
    ax.plot([Rh, xk, xk], [ym, ym, ym + 2.6], color=liq, lw=1.6, zorder=5); arrow((xk, ym + 2.6), (xr, ym + 2.6), liq)
    box(xr, ys_, "S11", "Slag", calc, sl, liq)
    box(xr, ym + 2.6, "S10", "Hot metal", calc, hm, liq)
    # scale bar and frame
    ax.plot([xl, xl + 5], [H + hd + 2.2, H + hd + 2.2], color=mut, lw=1.2); ax.text(xl + 2.5, H + hd + 2.0, "5 m", ha="center", va="bottom", fontsize=8, color=mut)
    ax.set_xlim(xl - 0.6, xr + 12.5); ax.set_ylim(H + hd + 4.2, -13.2); ax.set_aspect("equal")
    ax.text(xl, -12.6, f"Furnace and streams (to scale) · {('2-D ring model' if dim == '2D' else '1-D model')} · inputs left, outputs right",
            fontsize=9.5, fontweight="bold", color=ink, va="center")


# ----------------------------------------------------------------------------- mass and energy balance (Sankey)
IN_COLS = ["#1B9E77", "#2CB67D", "#66C2A5", "#0E7C66", "#7FD1AE", "#3AA6A0", "#A6DBA0"]
OUT_COLS = ["#D7301F", "#F46D43", "#FDAE61", "#B2182B", "#E7845C", "#C94F7C", "#F7B386", "#9E3D22", "#EF8A62", "#D6604D"]


def _band(ax, x0, y0a, y0b, x1, y1a, y1b, color, alpha=0.78):
    """A smooth band from the vertical segment (x0, y0a..y0b) to (x1, y1a..y1b)."""
    t = np.linspace(0, 1, 60); sm = t * t * (3 - 2 * t)
    x = x0 + (x1 - x0) * t
    top = y0a + (y1a - y0a) * sm; bot = y0b + (y1b - y0b) * sm
    ax.fill(np.concatenate([x, x[::-1]]), np.concatenate([top, bot[::-1]]), color=color, alpha=alpha, lw=0, zorder=2)


def _slots(heights, y_top, y_bot, min_slot):
    """Centres of the label slots on one side (each at least min_slot high), from top to bottom."""
    slot = [max(h, min_slot) for h in heights]
    free = (y_top - y_bot) - sum(slot)
    gap = free / max(len(slot) - 1, 1) if free > 0 else 0.0
    if free < 0:                                           # squeeze if needed
        f = (y_top - y_bot) / sum(slot); slot = [x * f for x in slot]; gap = 0.0
    ys, y = [], y_top
    for sl in slot:
        ys.append(y - sl / 2); y -= sl + gap
    return ys


def _sankey_panel(ax, title, b, scale, unit, fmt):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ins = [(n, v) for n, v in b["inputs"] if v > 1e-9 * b["total_in"]]
    outs = [(n, v) for n, v in b["outputs"] if v > 1e-9 * b["total_in"]]
    def merge(items):
        if len(items) <= 7:
            return items
        small = [(n, v) for n, v in items if v < 0.02 * b["total_in"]]
        big = [(n, v) for n, v in items if v >= 0.02 * b["total_in"]]
        return big + ([(f"others ({len(small)} < 2 %)", sum(v for _, v in small))] if small else [])
    ins, outs = merge(ins), merge(outs)
    diff = b["total_in"] - b["total_out"]
    if abs(diff) < 5e-4 * b["total_in"]:
        diff = 0.0
    tot = max(b["total_in"], b["total_out"]); k = 0.66 / tot
    xL, xN0, xN1, xR = 0.24, 0.44, 0.56, 0.76
    yc = 0.50; nh = tot * k; ny0, ny1 = yc - nh / 2, yc + nh / 2
    gap_col = TH["muted"]
    if diff > 0:
        outs = outs + [("not closed", diff)]
    elif diff < 0:
        ins = ins + [("not closed", -diff)]
    # node
    ax.add_patch(matplotlib.patches.FancyBboxPatch((xN0, ny0), xN1 - xN0, nh, boxstyle="round,pad=0.004,rounding_size=0.01",
                                                   facecolor=TH["ink"], edgecolor="none", zorder=3))
    ax.text((xN0 + xN1) / 2, yc, "furnace", ha="center", va="center", rotation=90, color=TH["bg"], fontsize=9, fontweight="bold", zorder=4)

    def side(items, left):
        hs = [v * k for _, v in items]
        ys = _slots(hs, 0.93, 0.07, 0.072)
        y_node = ny1
        for i, ((name, v), h, ysl) in enumerate(zip(items, hs, ys)):
            col = gap_col if name == "not closed" else (IN_COLS if left else OUT_COLS)[i % (len(IN_COLS) if left else len(OUT_COLS))]
            a0, a1 = ysl + h / 2, ysl - h / 2                     # outer end of the band
            n0, n1 = y_node, y_node - h; y_node -= h               # stacked at the node
            if left:
                _band(ax, xL, a0, a1, xN0, n0, n1, col, 0.35 if name == "not closed" else 0.8)
                ax.add_patch(matplotlib.patches.Rectangle((xL - 0.012, a1), 0.012, max(h, 0.002), color=col, lw=0, zorder=3))
                xt, ha = xL - 0.02, "right"
            else:
                _band(ax, xN1, n0, n1, xR, a0, a1, col, 0.35 if name == "not closed" else 0.8)
                ax.add_patch(matplotlib.patches.Rectangle((xR, a1), 0.012, max(h, 0.002), color=col, lw=0, zorder=3))
                xt, ha = xR + 0.022, "left"
            pct = 100 * v / b["total_in"]
            ax.text(xt, ysl + 0.012, name, ha=ha, va="bottom", fontsize=8.2, color=TH["ink"],
                    fontweight="bold" if name != "not closed" else "normal", style="italic" if name == "not closed" else "normal")
            ax.text(xt, ysl - 0.004, f"{fmt.format(v * scale)} {unit} · {pct:.1f} %", ha=ha, va="top", fontsize=7.6, color=TH["muted"])
    side(ins, True); side(outs, False)
    ok = abs(b["closure"]) < 1.0
    badge = "#2CB67D" if ok else ("#E0A100" if abs(b["closure"]) < 5 else "#D7301F")
    ax.text(0.5, 1.0, title, ha="center", va="bottom", fontsize=11, fontweight="bold", color=TH["ink"])
    ax.text(0.5, 0.975, f"in {fmt.format(b['total_in'] * scale)} · out {fmt.format(b['total_out'] * scale)} {unit} · "
            f"closure {b['closure']:+.2f} %", ha="center", va="top", fontsize=8.6, color=TH["bg"], fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", facecolor=badge, edgecolor="none"))


def plot_balance(fig, res):
    """Carbon, iron, oxygen and energy balances of the whole furnace as Sankey diagrams."""
    import bfbalance
    fig.clear(); prep(fig)
    B = bfbalance.balances(res)
    spec = [("C", "Carbon", 1e-3, "t/hr", "{:.2f}"), ("Fe", "Iron", 1e-3, "t/hr", "{:.2f}"),
            ("O", "Oxygen (oxygen that moves)", 1e-3, "t/hr", "{:.2f}"), ("Energy", "Energy", 1e-6, "10⁶ kcal/hr", "{:.1f}")]
    for i, (key, title, sc, unit, fmt) in enumerate(spec):
        ax = fig.add_axes([0.01 + 0.5 * (i % 2), 0.505 - 0.475 * (i // 2), 0.48, 0.41])
        _sankey_panel(ax, title, B[key], sc, unit, fmt)
    P = res["P_used"]; dim = "2-D, all rings" if res.get("dim") == "2D" else "1-D"
    mode = "Estimate (charge found)" if res.get("mode") == "estimate" else "Analyse (charge given)"
    fig.suptitle(f"{P.get('name', '')} · {P.get('model', '1967')} · {dim} · {mode}: mass and energy balance of the whole furnace",
                 fontweight="bold", fontsize=12, y=0.995)
    fig.text(0.5, 0.962, "band width = size of the stream · green = in, red = out, grey = not closed (in − out) · "
             "closure badge: green < 1 %, yellow < 5 %", ha="center", fontsize=8.8, color=TH["muted"])


# ----------------------------------------------------------------------------- v6: charging and design check
def plot_charging(fig, prof, n_rings=8, title="Burden distribution from the charging program"):
    """Layers of one charge across the throat radius, the ore share and the ring factors used by 2-D."""
    import bfcharge
    fig.clear()
    gs = fig.add_gridspec(1, 3, width_ratios=[1.4, 1, 1], wspace=0.32, left=0.06, right=0.98, top=0.86, bottom=0.14)
    rn = prof["r_norm"]; R = prof["r"][-1]
    a0 = fig.add_subplot(gs[0, 0])
    base = prof["surface"] - prof["t_ore"] - prof["t_coke"]
    a0.fill_between(rn, base, base + prof["t_coke"], color="#4D4D4D", alpha=0.85, lw=0, label="coke layer")
    a0.fill_between(rn, base + prof["t_coke"], prof["surface"], color="#C0504D", alpha=0.85, lw=0, label="ore layer")
    a0.plot(rn, prof["surface"], color="k", lw=0.8)
    for k, v in prof["landing"].items():
        col = "#4D4D4D" if k.startswith("coke") else "#C0504D"
        a0.axvline(v / R, color=col, lw=0.6, ls=":", alpha=0.7)
    a0.set_xlabel("radius r / R (0 = centre, 1 = wall)"); a0.set_ylabel("height of the burden (m)")
    a0.set_title("one charge: coke and ore layers (dotted: landing points)", fontsize=9); a0.legend(loc="lower left", fontsize=8)
    a1 = fig.add_subplot(gs[0, 1])
    a1.plot(rn, prof["ore_share"], color="#C0504D"); a1.set_ylim(0, 1)
    a1.set_xlabel("radius r / R"); a1.set_ylabel("ore share of the layer volume"); a1.set_title("ore / (ore + coke)", fontsize=9)
    a2 = fig.add_subplot(gs[0, 2])
    f = bfcharge.ring_ore_factors(prof, n_rings)
    a2.bar(np.arange(1, n_rings + 1), f, color="#C0504D", alpha=0.85); a2.axhline(1, color="k", lw=0.6)
    a2.set_xlabel("ring (1 = centre)"); a2.set_ylabel("ore share / mean"); a2.set_title(f"ore factor of {n_rings} rings (2-D)", fontsize=9)
    fig.suptitle(title, fontsize=11)


def plot_design(fig, res):
    """Design check: charging profile (2-D with the charging program) or a tuyere / raceway summary."""
    import bfdesign, bfcharge
    P = res["P_used"]
    try:
        prof = res.get("charging") or bfcharge.profile_for(P)
    except Exception:
        prof = None
    if prof is not None:
        plot_charging(fig, prof, int(P.get("n_rings", 8)),
                      "Burden distribution of this case's charging program" + ("" if res.get("charging") else " (not used: 1-D run)"))
    else:
        fig.clear(); fig.text(0.5, 0.5, "No charging program", ha="center")


# ----------------------------------------------------------------------------- v8.2: one plot at a time
def _is_cbar(ax):
    return getattr(ax, "_colorbar", None) is not None or ax.get_label() == "<colorbar>"


def panels(fig):
    """The plots of a figure as groups of axes (a plot with its twin axes), in drawing order, with a name for each.
    Colour bars belong to the plot whose image they show."""
    groups = []
    for ax in fig.axes:
        if _is_cbar(ax) or not ax.get_visible() or not ax.axison:
            continue
        pos = tuple(np.round(ax.get_position().bounds, 4))
        for g in groups:
            if g["pos"] == pos:
                g["axes"].append(ax); break
        else:
            groups.append(dict(pos=pos, axes=[ax]))
    out = []
    for i, g in enumerate(groups):
        leg = [t.get_text() for a in g["axes"] if a.get_legend() for t in a.get_legend().get_texts()]
        name = next((a.get_title() for a in g["axes"] if a.get_title()), "") or \
            (", ".join(leg[:4]) if leg else "") or next((a.get_xlabel() for a in g["axes"] if a.get_xlabel()), "") or \
            ("furnace drawing" if i == 0 else f"plot {i + 1}")
        out.append(dict(name=" ".join(name.split()), axes=g["axes"]))
    return out


def isolate(fig, k):
    """Keep only plot k of a figure (with its colour bar), enlarged to fill the figure. Returns False if there is
    nothing to do (one plot only)."""
    ps = panels(fig)
    if len(ps) < 2 or not (0 <= k < len(ps)):
        return False
    keep = ps[k]["axes"]
    ylab = next((a.get_ylabel() for p in ps for a in p["axes"][:1] if a.get_ylabel()), "")
    xlab = next((a.get_xlabel() for p in ps for a in p["axes"][:1] if a.get_xlabel()), "")
    cbars = {}
    for a in keep:
        for coll in list(a.collections) + list(a.images):
            cb = getattr(coll, "colorbar", None)
            if cb is not None:
                cbars[id(cb.ax)] = cb.ax
    for ax in list(fig.axes):
        if ax in keep or id(ax) in cbars:
            continue
        fig.delaxes(ax)
    right = 0.86 if cbars else 0.94
    for a in keep:
        a.set_position([0.08, 0.09, right - 0.08, 0.76]); a.set_anchor("C")
        a.tick_params(labelleft=True, labelbottom=True)
        if not a.get_ylabel() and a is keep[0] and ylab: a.set_ylabel(ylab)
        if not a.get_xlabel() and a is keep[0] and xlab: a.set_xlabel(xlab)
        a.title.set_fontsize(12)
    if cbars:
        keep[0].apply_aspect(); b = keep[0].get_position()                     # where the plot really is (equal aspect)
        for c in cbars.values():
            c.set_position([min(b.x1 + 0.015, 0.95), b.y0 + 0.08 * b.height, 0.016, 0.84 * b.height])
    for t in list(fig.texts):                                   # a figure note that pointed at other plots
        if t.get_position()[1] < 0.05: t.set_visible(False)
    return True
