"""2-D (r-z) blast furnace model: parallel ring columns.

The furnace is cut into n equal-area rings, from the axis (ring 1) to the wall (ring n). Every ring is a column from
the stock line to the tuyere level and is solved with the full 1-D model of bfmodel.py (same chemistry R1-R8, heat
transfer, melting, pressure). What makes it 2-D:

  * burden along the radius: the ore/coke ratio of each ring follows an input profile (uniform, more coke in the
    centre, more coke at the wall). This changes the ring's particle size, voidage use, iron oxide and coke amounts;
  * gas distribution: the blast is shared between the rings so that every ring has the SAME pressure drop from the
    tuyeres to the top (all rings start from the same raceway pressure and end at the same top pressure). The ring
    with more coke (bigger particles, less resistance) gets more gas, as in a real furnace;
  * wall heat loss: taken by the rings inside a wall layer of fixed thickness (input, default 1 m), by area;
  * results along the radius: top gas temperature and CO utilisation per ring, the height where melting starts in
    each ring (= the shape of the cohesive zone) and r-z maps;
  * one hearth below all rings: the liquids of all rings mix in the hearth pool (bfhearth.py).

Main simplification: no radial gas cross-flow inside the bed (each ring keeps its gas from the tuyeres to the top).
The solids descend straight down in every ring (uniform descent velocity over the cross-section).
"""
import copy, os, time
import numpy as np
import bfmodel as m
import bfhearth as bh

ORE_KEYS = ["W_ore", "W_lime", "W_Mn_ore", "W_metal_Fe", "W_silica"]
ORE_VOLS = ["sinter", "ore", "metal", "lime", "Mn_ore", "silica"]
OC_PROFILES = {"uniform": "Uniform", "centre coke": "More coke in the centre", "wall coke": "More coke at the wall"}


def ore_factors(n, profile="uniform", strength=0.2):
    """Ore share of each ring relative to the mean (area-weighted mean = 1), ring 1 = centre."""
    x = np.linspace(-1.0, 1.0, n) if n > 1 else np.zeros(1)        # -1 centre ... +1 wall
    if profile == "centre coke":
        f = 1.0 + strength * x
    elif profile == "wall coke":
        f = 1.0 - strength * x
    else:
        f = np.ones(n)
    f = np.clip(f, 0.05, None)
    return f / f.mean()                                             # equal areas -> plain mean


def wall_share(P, k, n):
    """Share of the wall heat loss taken by ring k of n equal-area rings.
    v6.2 default ("fade"): the loss per unit area fades exponentially with the distance from the wall,
    w(r) ~ exp(-(R - r) / lambda), lambda = P['wall_layer'] m at the belly. Smooth across the rings and independent of
    how many rings are used. "layer" (v6.0-6.1): spread evenly over a wall layer of that thickness (gives a step)."""
    return wall_share_edges(P, np.sqrt(k / n), np.sqrt((k + 1) / n))


def wall_share_edges(P, r_in, r_out):
    """Share of the wall heat loss taken by the annulus r_in..r_out (r/R) (v8.1: also for the equal-width Yagi grid)."""
    R = P["geo"]["D_belly"] / 2; lam = max(float(P.get("wall_layer", 1.0)), 1e-3) / R
    if P.get("wall_loss_shape", "fade") == "layer":
        rl = max(0.0, 1.0 - lam)
        overlap = max(0.0, r_out ** 2 - max(r_in, rl) ** 2)
        return overlap / (1.0 - rl ** 2)
    F = lambda x: 2 * lam * (np.exp((x - 1.0) / lam) * (x - lam) + lam * np.exp(-1.0 / lam))   # integral of w 2 rho drho
    return float((F(r_out) - F(r_in)) / F(1.0))


def ring_parameters(P, k, n, ore_f, gas_share, edges=None):
    """Parameter dictionary of ring k (0 = centre) of n equal-area rings. v8.1: edges = (r_in, r_out) (r/R) for an
    annulus of any width (the columns of the Yagi grid)."""
    a = 1.0 / n if edges is None else edges[1] ** 2 - edges[0] ** 2; o = ore_f[k]
    Q = copy.deepcopy(P)
    vol = P["bed_volumes"]; v_tot = sum(vol.values())
    v_ore = sum(vol.get(kk, 0.0) for kk in ORE_VOLS) / v_tot        # ore-bearing share of the bed volume
    v_coke = vol["coke"] / v_tot
    coke_f = max(1.0 - v_ore * o, 0.02) / v_coke                     # coke share of this ring relative to the mean
    for kk in ORE_KEYS:
        Q[kk] = P[kk] * a * o
    Q["W_coke"] = P["W_coke"] * a * coke_f
    Q["bed_volumes"] = {kk: (v * o if kk in ORE_VOLS else v * coke_f) for kk, v in vol.items()}
    Q["coke_mass_per_charge"] = P["coke_mass_per_charge"] * coke_f
    Q["Fs"] = P["Fs"] * a                                            # uniform descent velocity
    Q["Ch0"], Q["CL0"], Q["N_ore"] = P["Ch0"] * o, P["CL0"] * o, P["N_ore"] * o
    Q["L_fusion"] = P["L_fusion"] * a * o
    mass_P = sum(P[kk] for kk in ORE_KEYS) + P["W_coke"]; mass_Q = sum(Q[kk] for kk in ORE_KEYS) + Q["W_coke"]
    Q["rho_b0"] = P["rho_b0"] * (mass_Q / mass_P) / a
    # mean particle size of the ring (volume-weighted harmonic mean of ore and coke)
    vo, vc = v_ore * o, v_coke * coke_f; s = vo + vc
    d_ore_P = 1.0 / ((1.0 / P["dp"] - v_coke / P["dc"]) / v_ore) if v_ore > 0 else P["dp"]
    Q["dp"] = 1.0 / ((vo / d_ore_P + vc / P["dc"]) / s)
    # blast and oil
    Q["Fb"] = P["Fb"] * gas_share[k]; Q["W_oil"] = P["W_oil"] * gas_share[k]; Q["W_pci"] = P.get("W_pci", 0.0) * gas_share[k]
    Q["hearth_CO"] = P.get("hearth_CO", 0.0) * gas_share[k]         # hearth gas rises with the blast of each ring
    Q["hearth_Qrw"] = P.get("hearth_Qrw", 0.0) * gas_share[k]       # coupled: heat taken from the raceway gas, by gas share
    # geometry: same shape, area x a
    geo = dict(P["geo"])
    for kk in ("D_throat", "D_belly", "D_hearth"):
        geo[kk] = P["geo"][kk] * np.sqrt(a)
    Q["geo"] = m.complete_geometry(geo)
    Q["dust_ratio"] = P["dust_ratio"]
    Q = m.add_derived(Q)
    Q["Qw"] = max(P["Qw"] * (wall_share(P, k, n) if edges is None else wall_share_edges(P, *edges)), 1e-6)              # wall loss: only rings inside the wall layer
    Q["ref"] = m.reference_charge(Q)
    Q["ring"] = k
    return Q


def _ring_perm(r, Q, P):
    """Gas permeability of a ring at every height, as a function of the molar flux n (Nm3/(m2 hr)): returns
    a0(n) -> (a0z, a0r), a0 = n / (dp/dz) from the Ergun equation (the linearisation of Yagi et al. 1982, Eq. 3).
    Lumpy zone: the mixed bed of the 1-D model (same both ways). Cohesive band (the melting stage of the ring): ore and coke
    layers as in Yagi's Table 2 - softened ore layers with voidage cz_voidage (0.10), open coke layers; upward the layers
    are in series, sideways in parallel (gas finds the coke 'windows'). Below the melting zone and at the tuyere level
    (raceway): coke only."""
    Z = np.asarray(r["Z"]); A = np.array([m.area(z, Q["geo"]) for z in Z])
    rN = np.asarray(r["rho_N"]); mu = np.array([m.gas_viscosity(T) for T in r["T"]])
    rho = np.array([m.gas_density_actual(rn, T, pk / m.P_ATM) for rn, T, pk in zip(r["rho_N"], r["T"], r["P"])])
    layers = P.get("cz_layers", True)
    if layers:
        vol = Q["bed_volumes"]; tot = sum(vol.values())
        fo = sum(vol.get(k, 0.0) for k in ORE_VOLS) / tot; fc = vol["coke"] / tot; fo, fc = fo / (fo + fc), fc / (fo + fc)
        z1, z2 = float(r["z_melt"]), float(r["z_melt_end"])
        h = float(Z[1] - Z[0]); lo, hi = Z - h / 2, Z + h / 2
        part = lambda a, b: np.clip((np.minimum(hi, b) - np.maximum(lo, a)) / h, 0.0, 1.0)   # share of each cell in [a, b]
        zr = Z[-1] - float(P.get("raceway_zone", 0.3))               # just above the tuyeres: raceway, coke only
        fcz = part(z1, min(z2, zr)); fdr = np.clip(part(z2, 1e9) + part(zr, 1e9), 0.0, 1.0 - fcz)   # smooth band edges
    def one(n_, eps, dp):
        G = rN * np.maximum(n_, 1e-6); Re = dp * G / mu; Jk = 1.75 + 150.0 * (1 - eps) / Re
        return n_ / np.maximum(Jk * (1 - eps) * G ** 2 / (m.GC * eps ** 3 * dp * rho), 1e-12)
    def a0(n_):
        mix = one(n_, Q["eps"], Q["dp"]); az, ar = mix.copy(), mix.copy()
        if layers:
            coke = one(n_, Q["eps"], Q["dc"]); ore = one(n_, float(P.get("cz_voidage", 0.10)), Q["dp_ore"])
            czz = 1.0 / (fo / ore + fc / coke); czr = fo * ore + fc * coke       # layered band: series up, parallel sideways
            fm = 1.0 - fcz - fdr
            az = 1.0 / (fcz / czz + fdr / coke + fm / mix)                        # parts of a cell stacked: resistances add
            ar = fcz * czr + fdr * coke + fm * mix                                # side by side: conductances add
        return az, ar
    return a0, A


def yagi_flow(P, Qs, rings, prev=None, relax=0.5):
    """v8: 2-D gas flow of Yagi, Takeda & Omori (1982): Ergun's equation in r and z (linearised, Eq. 3) with continuity
    (Eqs. 4-5), solved by finite volumes on the ring x height grid (Yagi used finite elements). Gas made by the reactions
    (R2, R3, R4, R6, R8) is the source; the top is at P0; all gas enters at the tuyere level, where the pressure is the
    same in every ring. Returns the gas share entering each ring, and for every ring the pressure profile, the gas carrier
    along the height and the gas entering from the neighbour rings (used by the ring model as 'cross-flow')."""
    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import spsolve
    n = len(rings); Z = np.asarray(rings[0]["Z"]); N = len(Z); h = float(Z[1] - Z[0])
    perm = []; A = np.zeros((n, N)); S = np.zeros((n, N)); nflux = np.zeros((n, N))
    for k, (r, Q) in enumerate(zip(rings, Qs)):
        f, A[k] = _ring_perm(r, Q, P); perm.append(f)
        S[k] = 22.4 * A[k] * (r["R2"] + r["R3"] + r["R4"] + r["R6"] + 2 * r["R8"])    # gas made, Nm3/hr per m height
        nflux[k] = np.maximum(np.asarray(r["F"]), 1e-6) / A[k]
    Rz = np.array([m.diameter(z, P["geo"]) / 2 for z in Z])
    rm = np.sqrt((np.arange(n) + 0.5) / n); rb = np.sqrt((np.arange(n - 1) + 1.0) / n)
    Ftot = float(sum(r["F"][-1] for r in rings)); P0 = float(P["P0"])
    nu = n * (N - 2) + 1; ib = nu - 1
    idx = lambda k, j: k * (N - 2) + (j - 1)
    for inner in range(int(P.get("yagi_inner", 30))):           # Yagi's iteration: a0 from the last flow, solve again
        a0 = np.zeros((n, N)); ar = np.zeros((n, N))
        for k in range(n):
            a0[k], ar[k] = perm[k](nflux[k])
        Cax = 0.5 * (A[:, :-1] + A[:, 1:]) * 0.5 * (a0[:, :-1] + a0[:, 1:]) / h         # face j+1/2
        hm = 2 * ar[:-1] * ar[1:] / (ar[:-1] + ar[1:])
        Crad = (2 * np.pi * rb[:, None] * Rz[None, :] * h) * hm / ((rm[1:] - rm[:-1])[:, None] * Rz[None, :])   # k <-> k+1
        M = lil_matrix((nu, nu)); b = np.zeros(nu)
        for k in range(n):
            for j in range(1, N - 1):
                i = idx(k, j); M[i, i] += Cax[k, j - 1] + Cax[k, j]; b[i] += S[k, j] * h
                if j - 1 == 0: b[i] += Cax[k, j - 1] * P0
                else: M[i, idx(k, j - 1)] -= Cax[k, j - 1]
                if j + 1 == N - 1: M[i, ib] -= Cax[k, j]
                else: M[i, idx(k, j + 1)] -= Cax[k, j]
                for kk, c in ((k - 1, Crad[k - 1, j] if k > 0 else 0.0), (k + 1, Crad[k, j] if k < n - 1 else 0.0)):
                    if c > 0.0:
                        M[i, i] += c; M[i, idx(kk, j)] -= c
            M[ib, ib] += Cax[k, N - 2]; M[ib, idx(k, N - 2)] -= Cax[k, N - 2]; b[ib] += S[k, N - 1] * h / 2
        b[ib] += Ftot
        sol = spsolve(M.tocsr(), b)
        Pf = np.empty((n, N)); Pf[:, 0] = P0; Pf[:, -1] = sol[ib]
        for k in range(n):
            Pf[k, 1:N - 1] = sol[k * (N - 2):(k + 1) * (N - 2)]
        Fface = Cax * (Pf[:, 1:] - Pf[:, :-1])                                      # up-flow through face j+1/2
        Fin = Fface[:, -1] - S[:, -1] * h / 2                                         # gas entering at the tuyere level
        Fn = np.empty((n, N)); Fn[:, 0] = Fface[:, 0]; Fn[:, -1] = Fin; Fn[:, 1:-1] = 0.5 * (Fface[:, :-1] + Fface[:, 1:])
        Fn = np.maximum(Fn, 0.02 * Fn.mean())
        new_n = Fn / A; ch = float(np.max(np.abs(new_n - nflux) / nflux))
        nflux = 0.5 * nflux + 0.5 * new_n
        if ch < 1e-3:
            break
    Frad = Crad * (Pf[:-1] - Pf[1:])                                                  # k -> k+1 at every height
    out = []
    for k, r in enumerate(rings):
        inn = np.zeros(N); sx = {q: np.zeros(N) for q in ("T", "x", "y", "w")}
        for kk, fl in ((k - 1, Frad[k - 1] if k > 0 else None), (k + 1, -Frad[k] if k < n - 1 else None)):
            if fl is None: continue
            f = np.maximum(fl, 0.0); inn += f
            for q in sx: sx[q] += f * np.asarray(rings[kk][q])
        d = {q: np.where(inn > 0, sx[q] / np.maximum(inn, 1e-12), np.asarray(r[q])) for q in sx}
        car = Fn[k] * (1 - np.asarray(r["x"]) - np.asarray(r["y"])); c = np.clip(car / car[-1], 0.25, 4.0)
        Lin = np.minimum(inn / h, 2.0 * Fn[k] / h)                       # safety: at most 2 x the ring flow per cell
        xf = dict(Z=Z.copy(), c=c, Lin=Lin, Td=d["T"], xd=d["x"], yd=d["y"], wd=d["w"])
        if prev is not None:                                                         # under-relax the coupling
            for q in ("c", "Lin", "Td", "xd", "yd", "wd"):
                xf[q] = relax * xf[q] + (1 - relax) * prev["xf"][k][q]
        out.append(xf)
    Pfix = Pf if prev is None else relax * Pf + (1 - relax) * prev["P"]
    g = np.maximum(Fin, 0.02 * Ftot / n) / np.maximum(Fin, 0.02 * Ftot / n).sum()   # every ring keeps some tuyere gas
    if prev is not None:
        g = relax * g + (1 - relax) * prev["g"]; g = g / g.sum()
    err = float(np.max(np.mean(np.abs(Fn - prev["F"]), axis=1) / Fn.mean(axis=1))) if prev is not None else 1.0
    lateral = float(np.abs(Frad).sum(axis=0).max() / Ftot) if n > 1 else 0.0
    return dict(g=g, xf=out, P=Pfix, F=Fn, Frad=Frad, err=err, lateral=lateral, dp=float(Pf[0, -1] - P0))


def _solve_ring(args):
    """Solve one ring in a separate process (no callback: progress is reported per finished ring)."""
    Q, init, solver = args
    return m.solve_furnace(Q, init=init, **solver)


def default_workers(n):
    """Rings solved at the same time: one per CPU core, keeping one core free for the window."""
    return max(1, min(n, (os.cpu_count() or 1) - 1))


def composite(P, rings, a):
    """Area-weighted mean profiles of the rings, in the form of a 1-D result (for the 1-D plots and tables)."""
    base = rings[len(rings) // 2]
    c = dict(base)
    keys = [k for k, v in base.items() if isinstance(v, np.ndarray) and v.shape == base["Z"].shape and k != "Z"]
    for k in keys:
        c[k] = sum(ai * r[k] for ai, r in zip(a, rings))
    for k in ("F", "G"):
        if k in base:
            c[k] = sum(r[k] for r in rings) if k == "F" else c[k]
    c["z_melt"] = float(sum(ai * r["z_melt"] for ai, r in zip(a, rings)))
    c["z_melt_end"] = float(sum(ai * r["z_melt_end"] for ai, r in zip(a, rings)))
    c["P_used"] = P
    c["mb"] = dict(base["mb"]); c["mb"]["Wp"] = sum(r["mb"]["Wp"] for r in rings)
    c["Ws"] = sum(r["Ws"] for r in rings)
    c["converged"] = all(r["converged"] for r in rings)
    c["seconds"] = sum(r["seconds"] for r in rings)
    return c


def solve_2d(P, n=None, profile=None, strength=None, max_split=6, tol_dp=0.03, verbose=True, callback=None,
             init=None, workers=None, **solver):
    """Solve the ring model. Returns a result dict with dim = "2D".

    Speed: the whole furnace is solved once (1-D) as the first guess of every ring; the gas splits before the last
    one use a looser stop tolerance; rings are solved in parallel processes (one per CPU core) when workers > 1.
    """
    tic = time.time()
    n = int(n or P.get("n_rings", 4)); profile = profile or P.get("oc_profile", "uniform")
    strength = P.get("oc_strength", 0.2) if strength is None else strength
    workers = default_workers(n) if workers is None else max(1, int(workers))
    if profile == "charging":                       # v6: from the charging program (bfcharge)
        import bfcharge
        prof = bfcharge.profile_for(P); ore_f = bfcharge.ring_ore_factors(prof, n)
    else:
        prof = None; ore_f = ore_factors(n, profile, strength)
    a = np.full(n, 1.0 / n)
    same = init is not None and init.get("dim") == "2D" and len(init["gas_share"]) == n
    g = np.array(init["gas_share"]) if same else a.copy()
    prev = list(init["rings"]) if same else [None] * n
    P = dict(P); hist = []; h = None
    solver = dict(solver); solver.setdefault("verbose", False)
    full_tol, full_win = solver.get("drift_tol", 0.3), solver.get("window", 30)
    loose = dict(solver, drift_tol=max(full_tol, 1.5), window=min(full_win, 15))
    stop = [False]

    def report(d):
        if callback is not None and callback(d) is False:
            stop[0] = True

    def cb_ring(k, step):
        if callback is None:
            return None
        def cb(it, Z, prof, row):
            ok = callback(dict(ring=k, n=n, step=step, it=it, Z=Z, prof=prof, row=row))
            if ok is False:
                stop[0] = True
            return ok
        return cb

    if all(x is None for x in prev):                                 # first guess for every ring: the whole furnace (1-D)
        base = m.solve_furnace(P, init=init if (init is not None and init.get("dim") != "2D") else None,
                               callback=cb_ring(-1, -1), **loose)
        if not stop[0]:
            prev = [base] * n
    pool = None
    if workers > 1:
        try:
            from concurrent.futures import ProcessPoolExecutor
            pool = ProcessPoolExecutor(max_workers=workers)
        except Exception:
            pool = None
    final = False; rings = prev
    yagi = P.get("gas_flow", "split") == "yagi"; yf = None
    if yagi and same and init.get("yagi_state") is not None:          # continue a Yagi run where it stopped
        yf = init["yagi_state"]
    if yagi:
        max_split = max(max_split, int(P.get("yagi_iter", 12)))
    try:
        for step in range(max_split):
            if stop[0]:
                break
            opts = dict(solver) if final else dict(loose)
            Qs = [ring_parameters(P, k, n, ore_f, g) for k in range(n)]
            if yf is not None:                                           # v8: cross-flow and the 2-D pressure field
                for k in range(n):
                    xf = {q: v.copy() for q, v in yf["xf"][k].items()}; xf["Fb0"] = Qs[k]["Fb"]
                    Qs[k]["_xf"] = xf; Qs[k]["_P_fixed"] = yf["P"][k].copy()
            report(dict(split_start=step, n=n, workers=workers if pool else 1, final=final))
            if pool is not None:
                o = {k: v for k, v in opts.items() if k != "callback"}
                futs = [pool.submit(_solve_ring, (Qs[k], prev[k], o)) for k in range(n)]
                rings = [None] * n
                from concurrent.futures import as_completed
                index = {f: k for k, f in enumerate(futs)}
                for f in as_completed(futs):
                    k = index[f]; rings[k] = f.result()
                    report(dict(ring_done=k, n=n, step=step, T0=float(rings[k]["T"][0]), sweeps=len(rings[k]["history"])))
                    if stop[0]:
                        break
                if stop[0]:
                    for f in futs:
                        f.cancel()
                    break
            else:
                rings = []
                for k in range(n):
                    rings.append(m.solve_furnace(Qs[k], init=prev[k], callback=cb_ring(k, step), **opts))
                    if stop[0]:
                        break
                if stop[0]:
                    break
            dp = np.array([r["P"][-1] - r["P"][0] for r in rings])
            dp_mean = float(np.sum(g * dp))
            if yagi:                                                     # v8: solve the 2-D pressure field again
                dp_old = yf["dp"] if yf is not None else None
                yf = yagi_flow(P, Qs, rings, prev=yf, relax=float(P.get("yagi_relax", 0.3)))
                ddp = abs(yf["dp"] - dp_old) / yf["dp"] if dp_old else 1.0
                err = max(yf["err"], ddp) if step >= 5 else 1.0          # flow AND pressure drop steady, >= 6 rounds
                hist.append(dict(step=step + 1, gas_share=g.copy(), dp=dp.copy(), err=err, final=final, lateral=yf["lateral"]))
                if verbose:
                    print(f"  2-D gas flow {step + 1}{' (final)' if final else ''}: entering shares {np.round(yf['g'], 3)}, "
                          f"pressure drop {yf['dp']:.0f} kgf/m2, flow change {100 * err:.1f} %, sideways {100 * yf['lateral']:.1f} %")
            else:
                err = float(np.max(np.abs(dp / dp_mean - 1)))
                hist.append(dict(step=step + 1, gas_share=g.copy(), dp=dp.copy(), err=err, final=final))
                if verbose:
                    print(f"  gas split {step + 1}{' (final, full tolerance)' if final else ''}: shares {np.round(g, 3)}, "
                          f"pressure drop {np.round(dp)} kgf/m2, max diff {100 * err:.1f} %")
            report(dict(split=hist[-1]))
            prev = rings
            # hearth: hot metal from all rings -> pig composition for the overall balance of every ring
            if P.get("hearth", True):
                tmp = composite(P, rings, a); tmp.update(dim="2D", rings=rings)
                h = bh.hearth_for(P, tmp, "analyse")
                bh.couple(P, h, relax=0.7 if P.get("heat_method") == "coupled" else 1.0)
            if final:
                break
            if err < tol_dp or step >= max_split - 2:
                final = True                                         # one more split with the full stop tolerance
                continue
            if yagi:
                g = yf["g"].copy(); continue
            # Ergun: dP ~ G^1.8 -> new share ~ share * (dp_mean/dp)^(1/1.8), slightly damped
            g = g * (dp_mean / dp) ** (0.8 / 1.8); g = g / g.sum()
    finally:
        if pool is not None:
            pool.shutdown(wait=False, cancel_futures=True)
    if stop[0] and not hist:
        raise RuntimeError("Stopped by the user before the first gas split was finished (no 2-D result yet).")
    rings = prev
    res = composite(P, rings, a)
    R = np.sqrt(np.cumsum(a))                                         # outer radius of each ring / wall radius
    r_mid = np.sqrt(np.cumsum(a) - a / 2)
    if yagi and yf is not None:
        res["yagi"] = dict(F=yf["F"], Frad=yf["Frad"], P=yf["P"], lateral=yf["lateral"], dp=yf["dp"])
        res["yagi_state"] = dict(yf, xf=[{q: v for q, v in x.items() if q != "_fn"} for x in yf["xf"]])
    res.update(dim="2D", gas_flow="yagi" if yagi else "split", rings=rings, area_share=a, gas_share=g, ore_factor=ore_f, charging=prof, r_out=R, r_mid=r_mid,
               split_history=hist, profile=profile, strength=strength, stopped=stop[0], workers=workers if pool else 1,
               split_converged=bool(hist and hist[-1]["err"] < 2 * tol_dp), seconds_total=time.time() - tic, mode="analyse")
    if h is not None:
        res["hearth"] = h
    return res


def solve_2d_estimate(P, callback=None, verbose=True, **solver):
    """Estimate mode for 2-D: the charge (ore and coke) is found with the 1-D model + hearth (closes the carbon balance
    and reduces the ore), then the rings are solved with that charge."""
    import bfhearth
    s1 = {k: v for k, v in solver.items() if k not in ("workers", "max_split", "tol_dp", "n", "profile", "strength", "init")}
    cb1 = None
    if callback is not None:
        def cb1(it, Z, prof, row):
            return callback(dict(ring=-1, n=0, step=-1, it=it, Z=Z, prof=prof, row=row))
    r1 = bfhearth.solve_1d_with_hearth(P, mode="estimate", callback=cb1, verbose=False, **s1)
    if r1.get("stopped"):
        raise RuntimeError("Stopped by the user during the charge search (no 2-D result yet).")
    P2 = dict(r1["P_used"]); P2["_estimate"] = True
    res = solve_2d(P2, callback=callback, verbose=verbose, init=r1, **solver)
    res.update(mode="estimate", estimate_1d=dict(W_ore=P2["W_ore"], W_coke=P2["W_coke"], outer=r1.get("outer")),
               outer=r1.get("outer"))
    return res


def ring_table(res):
    """One row per ring: radius, ore share, gas share, top gas, melting height, reduction at the tuyere."""
    rows = []
    import bfplots
    soft, m1, m2, ts = bfplots.cohesive_bounds(res)
    for k, r in enumerate(res["rings"]):
        s = m.summary(r)
        rows.append({"ring": k + 1, "r/R (middle)": res["r_mid"][k], "ore share (× mean)": res["ore_factor"][k],
                     "gas share": res["gas_share"][k], "top gas T (K)": s["top gas temperature T0 (K)"],
                     "CO utilisation (%)": 100 * s["CO utilisation y0/(x0+y0)"],
                     f"softening ({ts:.0f} K) at z (m)": soft[k],
                     "melting starts at z (m)": s["melting starts at z (m)"], "melting ends at z (m)": m2[k],
                     "f_s at tuyere": s["f_s at the tuyere"], "pressure drop (kgf/m2)": s["pressure drop top->tuyere (kgf/m2)"],
                     "pig iron (t/hr)": r["mb"]["Wp"] / 1e3})
    return rows


def kpis(res):
    """Summary rows of a 2-D result (same style as bfcase.kpis)."""
    rt = ring_table(res); Wp = sum(r["mb"]["Wp"] for r in res["rings"])
    F0 = [r["F"][0] for r in res["rings"]]
    T0 = sum(f * r["T"][0] for f, r in zip(F0, res["rings"])) / sum(F0)
    x0 = sum(f * r["x"][0] for f, r in zip(F0, res["rings"])) / sum(F0)
    y0 = sum(f * r["y"][0] for f, r in zip(F0, res["rings"])) / sum(F0)
    mode = "estimate (charge from 1-D)" if res.get("mode") == "estimate" else "analyse"
    import bfcase
    hm = bfcase.HEAT_METHOD_SHORT.get(res["P_used"].get("heat_method", "paper"), "?")
    grid = res.get("method") == "yagi_grid"; unit = "columns" if grid else "rings"
    rows = [("Model / mode", f"{res['P_used'].get('model', '1967')} · 2-D {'grid, Yagi 1982' if grid else 'rings'} ({len(rt)} {unit}) · {mode} · heat balance: {hm}"),
            (f"Pig iron rate (all {unit})", f"{Wp / 1e3:.1f} t/hr"),
            ("Ore / coke charge", f"{res['P_used']['W_ore'] / 1e3:.1f} / {res['P_used']['W_coke'] / 1e3:.1f} t/hr"),
            ("Top gas temperature T₀ (mixed)", f"{T0:.1f} K"), ("Top gas CO / CO₂ (mixed)", f"{x0:.3f} / {y0:.3f}"),
            ("CO utilisation (mixed)", f"{100 * y0 / (x0 + y0):.1f} %"),
            ("Top gas T centre → wall", " / ".join(f"{r['top gas T (K)']:.0f}" for r in rt) + " K"),
            ("Cohesive zone top (softening) centre → wall", " / ".join(f"{v:.1f}" for v in [list(r.values())[6] for r in rt]) + " m"),
            ("Melting starts centre → wall", " / ".join(f"{r['melting starts at z (m)']:.1f}" for r in rt) + " m"),
            ("Gas share centre → wall", " / ".join(f"{100 * r['gas share']:.0f}" for r in rt) + " %"),
            ("Pressure drop", f"{np.mean([r['pressure drop (kgf/m2)'] for r in rt]):.0f} kgf/m²"),
            ("2-D gas flow", (f"Yagi (1982) grid: pressure and gas solved on the r–z grid; {100 * res['grid']['lateral']:.0f} % of the gas "
                              f"leaves the top in another column than it entered" if grid else
                              f"v8 Yagi pressure on rings, up to {100 * res['yagi']['lateral']:.0f} % crossing" if res.get("yagi") else
                              "same pressure drop in every ring, gas straight up (v7)")),
            ("Top dust (calculated)", f"{res['P_used']['W_dust'] / 1e3:.2f} t/hr")]
    h = res.get("hearth")
    if h:
        rows += [("Hot metal T (hearth)", f"{h['T_hm']:.0f} K"),
                 ("Hot metal C / Si / Mn", f"{h['C']:.2f} / {h['Si']:.2f} / {h['Mn']:.2f} %")]
    what = ("grid converged" if res["split_converged"] else ("stopped by user" if res.get("stopped") else "grid NOT converged")) \
        if grid else ("gas split converged" if res["split_converged"] else ("stopped by user" if res.get("stopped") else "gas split NOT converged"))
    rows += [("Solver", what + f", {len(res['split_history'])} {'sweeps' if grid else 'splits'}, {res['seconds_total']:.0f} s")]
    return rows
