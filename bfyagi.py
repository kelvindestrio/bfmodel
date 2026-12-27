"""2-D blast furnace model on an r-z grid, gas flow after Yagi, Takeda & Omori (1982)  (v8.1).

Not a ring model. The shaft (stock line -> tuyere level) is one grid of cells:
  * nr columns of EQUAL WIDTH in r/R (as Yagi's grid), N heights (the same grid as the 1-D model);
  * GAS - solved on the whole grid at once:
      - pressure: Ergun's equation in r and z, linearised as Yagi (Eq. 3, a0 = n / grad p) and repeated with the new
        flow, with continuity (Eqs. 4-5) and the gas made by the reactions as source. Top: P0. Tuyere level: one common
        pressure (the bosh gas spreads by itself over the bottom);
      - permeability: the mixed bed of the 1-D model in the lumpy zone; in the cohesive zone (melting stage of every
        column) ore and coke LAYERS (Yagi Table 2: softened ore voidage 0.10, open coke), in series upward and in
        parallel sideways; coke only below it and in the raceway zone;
      - gas composition (CO, CO2, H2) and gas enthalpy: finite volumes with upwind fluxes along the 2-D flow field,
        reaction sources from the Muchi / Yagi-Muchi rates, gas -> solid heat transfer and wall loss. Gas can go up,
        sideways and (if the pressure says so) down; nothing is kept inside a column;
  * SOLIDS - move straight down in every column (plug flow, as in Muchi's and Yagi's models); each column is marched
    from the top with the 1-D solid equations (heating, reduction R1-R8, melting) using the gas of its cells;
  * gas and solids are solved in turn until the gas temperature field stops drifting; the hearth below is the same
    as in the other models (all liquids mix in one pool).
The kinetics (1967 / 1970a / 1970b) are those chosen for the run - Yagi (1982) himself had no reactions.
"""
import copy, time
import numpy as np
import pandas as pd
import bfmodel as m
import bf2d
import bfhearth as bh


def grid_edges(nr):
    """Column edges in r/R: equal width (Yagi's grid)."""
    return np.linspace(0.0, 1.0, nr + 1)


def column_ore_factors(P, edges):
    """Ore share of each column relative to the area-weighted mean, from the chosen radial burden profile."""
    a = edges[1:] ** 2 - edges[:-1] ** 2; mid = 0.5 * (edges[1:] + edges[:-1])
    prof = P.get("oc_profile", "uniform"); s = float(P.get("oc_strength", 0.2))
    if prof == "charging":
        import bfcharge
        cp = bfcharge.profile_for(P); rn, x = cp["r_norm"], cp["ore_share"]; w = 2 * rn; f = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (rn >= lo) & (rn <= hi)
            f.append(float(np.trapezoid((x * w)[sel], rn[sel]) / max(np.trapezoid(w[sel], rn[sel]), 1e-12)) if sel.sum() > 1
                     else float(np.interp(0.5 * (lo + hi), rn, x)))
        f = np.array(f)
    else:
        u = 2 * mid ** 2 - 1                                   # -1 centre ... +1 wall (by area, as the ring profiles)
        f = 1 + s * u if prof == "centre coke" else (1 - s * u if prof == "wall coke" else np.ones_like(mid))
    f = np.clip(f, 0.05, None)
    return f / np.sum(a * f), (prof if prof == "charging" else None)


def _setup(Q, t_c):
    """Material balance, slag, raceway gas and wall coefficient of one column (as at the start of solve_furnace)."""
    mb = m.overall_material_balance(Q); Ws = m.slag_rate(Q, mb["Wp"])
    rw = m.raceway_conditions(Q, t_c=t_c)
    rw0 = m.raceway_conditions(Q)
    ctx = dict(phi_H=rw0["F1"] * rw0["w1"], Ws=Ws, U=m.wall_heat_transfer_coefficient(Q, 572.0, rw0["Tm"]))
    ctx["_phiH0"] = ctx["phi_H"]
    return mb, Ws, rw, ctx


def pressure_field(P, cols, Qs, A, S, edges, Ftot, nflux=None, inner=8):
    """Yagi's 2-D gas flow on the grid: returns P (nr, N), up-flow through the faces Fz (nr, N-1), sideways flow
    Frad (nr-1, N) (column i -> i+1) and the flux used for the permeability."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    nr = len(cols); Z = np.asarray(cols[0]["Z"]); N = len(Z); h = float(Z[1] - Z[0]); P0 = float(P["P0"])
    perm = [bf2d._ring_perm(c, Q, P)[0] for c, Q in zip(cols, Qs)]
    Rz = np.array([m.diameter(z, P["geo"]) / 2 for z in Z])
    rm = 0.5 * (edges[1:] + edges[:-1]); rb = edges[1:-1]
    if nflux is None:
        nflux = np.maximum(np.array([c["Fcell"] for c in cols]), 1e-6) / A
    ni = N - 2; nu = nr * ni + 1; ib = nu - 1
    I = np.arange(nr)[:, None] * ni + (np.arange(1, N - 1)[None, :] - 1)          # unknown index of interior nodes
    for it in range(inner):
        az = np.zeros((nr, N)); ar = np.zeros((nr, N))
        for k in range(nr):
            az[k], ar[k] = perm[k](nflux[k])
        Cax = 0.5 * (A[:, :-1] + A[:, 1:]) * 0.5 * (az[:, :-1] + az[:, 1:]) / h       # face j+1/2
        hm = 2 * ar[:-1] * ar[1:] / np.maximum(ar[:-1] + ar[1:], 1e-30)
        Crad = 2 * np.pi * rb[:, None] * Rz[None, :] * h * hm / ((rm[1:] - rm[:-1])[:, None] * Rz[None, :])
        rows, colsI, vals = [], [], []; b = np.zeros(nu)
        def add(r_, c_, v_):
            rows.append(np.ravel(r_)); colsI.append(np.ravel(c_)); vals.append(np.ravel(v_))
        # axial: node j with node j-1 (face j-1) and j+1 (face j)
        up = Cax[:, 0:N - 2]; dn = Cax[:, 1:N - 1]
        add(I, I, up + dn)
        b[I.ravel()] += (S[:, 1:N - 1] * h).ravel()
        b[I[:, 0]] += up[:, 0] * P0                                              # j-1 = 0: top pressure
        add(I[:, 1:], I[:, :-1], -up[:, 1:])
        add(I[:, :-1], I[:, 1:], -dn[:, :-1])
        add(I[:, -1], np.full(nr, ib), -dn[:, -1])                                # j+1 = N-1: common bottom pressure
        # radial
        cr = Crad[:, 1:N - 1]
        add(I[:-1], I[:-1], cr); add(I[1:], I[1:], cr); add(I[:-1], I[1:], -cr); add(I[1:], I[:-1], -cr)
        # bottom plenum
        cb = Cax[:, N - 2]
        add(np.full(nr, ib), np.full(nr, ib), cb); add(np.full(nr, ib), I[:, -1], -cb)
        b[ib] += Ftot + float(np.sum(S[:, N - 1]) * h / 2)
        M = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(colsI))), shape=(nu, nu)).tocsr()
        sol = spsolve(M, b)
        Pf = np.empty((nr, N)); Pf[:, 0] = P0; Pf[:, -1] = sol[ib]; Pf[:, 1:-1] = sol[I]
        Fz = Cax * (Pf[:, 1:] - Pf[:, :-1])                                       # up-flow through face j+1/2
        Fn = np.empty((nr, N)); Fn[:, 0] = Fz[:, 0]; Fn[:, -1] = Fz[:, -1]; Fn[:, 1:-1] = 0.5 * (Fz[:, :-1] + Fz[:, 1:])
        new = np.maximum(np.abs(Fn), 1e-3 * np.abs(Fn).mean()) / A
        ch = float(np.max(np.abs(new - nflux) / nflux)); nflux = 0.5 * nflux + 0.5 * new
        if ch < 2e-3:
            break
    Frad = Crad * (Pf[:-1] - Pf[1:]); Frad[:, 0] = 0.0; Frad[:, -1] = 0.0
    return Pf, Fz, Frad, nflux


def _rates(cols, Qs, ctxs, gas, sol, Z):
    """Rates and heat terms in every cell (balance_equations of the column at the cell state)."""
    nr, N = gas["T"].shape
    out = {k: np.zeros((nr, N)) for k in ("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "hp", "rho_N", "w", "v",
                                         "q4g", "A", "C", "melted")}
    for i in range(nr):
        Q, ctx, c = Qs[i], ctxs[i], cols[i]
        h = float(Z[1] - Z[0])
        for j, z in enumerate(Z):
            phi = min(max((z + h / 2 - c["z_melt"]) / h, 0.0), 1.0)      # melted share of the cell (smooth front)
            s = [gas["T"][i, j], sol["t"][i, j], min(sol["fs"][i, j], 1.0), min(sol["fl"][i, j], 1.0), gas["x"][i, j],
                 max(gas["y"][i, j], 0.0), sol["rhob"][i, j], gas["P"][i, j], gas["w"][i, j], sol["fc"][i, j], sol["fsi"][i, j]]
            exs = [(1.0 - phi, m.balance_equations(z, s, False, ctx, Q, extra=True)[1])] if phi < 1.0 else []
            if phi > 0.0:
                exs.append((phi, m.balance_equations(z, s, True, ctx, Q, extra=True)[1]))
            for k in ("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "hp", "rho_N", "w", "v", "q4g", "A"):
                out[k][i, j] = sum(wt * ex[k] for wt, ex in exs)
            ex = exs[-1][1]
            out["C"][i, j] = m.gas_specific_heat(s[0], s[4], s[5], ex["w"], ex["v"])[0]
            out["melted"][i, j] = phi
        Q["Fb"] = Q["_xf"]["Fb0"]; ctx["phi_H"] = ctx["_phiH0"]
    return out


def _transport(Fz, Frad, Fin, src, bval, diag_extra=None):
    """Steady upwind finite volumes for one gas quantity phi on the grid:
    (sum of outflows) phi_c - sum(inflow * phi_upwind) + diag_extra * phi_c = src + Fin * phi_bottom."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    nr, N = src.shape; idx = np.arange(nr * N).reshape(nr, N)
    rows, cols, vals = [], [], []; inflow = np.zeros((nr, N))
    def link(rcv, snd, f):                       # f >= 0: flow from cell snd into cell rcv
        m_ = f > 0
        rows.append(rcv[m_]); cols.append(snd[m_]); vals.append(-f[m_]); np.add.at(inflow, np.unravel_index(rcv[m_], (nr, N)), f[m_])
    # axial faces j+1/2 between node j (above) and j+1 (below); Fz > 0 = up
    link(idx[:, :-1], idx[:, 1:], np.maximum(Fz, 0)); link(idx[:, 1:], idx[:, :-1], np.maximum(-Fz, 0))
    # radial faces between column i and i+1; Frad > 0 = outward
    link(idx[1:], idx[:-1], np.maximum(Frad, 0)); link(idx[:-1], idx[1:], np.maximum(-Frad, 0))
    inflow[:, -1] += Fin
    b = src.copy(); b[:, -1] += Fin * bval
    return rows, cols, vals, inflow, b, idx


def _solve_scalar(links, out_total, extra, b):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    rows, cols, vals, inflow, _, idx = links
    n = idx.size
    d = (out_total + (extra if extra is not None else 0.0)).ravel()
    M = coo_matrix((np.concatenate(vals + [d]), (np.concatenate(rows + [idx.ravel()]), np.concatenate(cols + [idx.ravel()]))),
                   shape=(n, n)).tocsr()
    return spsolve(M, b.ravel()).reshape(idx.shape)


def _column_result(Q, ctx, mb, Ws, rw, Z, gas, sol, i, info, hist, conv, sec):
    c = info[i]
    r = dict(Z=Z.copy(), T=gas["T"][i].copy(), x=gas["x"][i].copy(), y=gas["y"][i].copy(), w=gas["w"][i].copy(),
             P=gas["P"][i].copy(), **{k: sol[k][i].copy() for k in m.SOLID_KEYS}, mode="analyse", stopped=False,
             z_melt=c["z_melt"], z_melt_end=c["z_melt_end"], melted_fraction=c["m_end"], ctx=dict(ctx), mb=mb, rw=rw, Ws=Ws,
             P_used=Q, history=pd.DataFrame(hist), converged=conv, seconds=sec)
    xf = Q["_xf"]; xf.pop("_fn", None)
    r = m.add_profiles(Q, r)
    return r


def solve_yagi(P, nr=None, init=None, verbose=True, callback=None, max_iter=400, drift_tol=0.3, window=20,
               relax=0.7, hearth_every=10, **solver):
    """Solve the r-z grid model. Returns a 2-D result (same keys as the ring model, columns in res['rings'],
    plus res['grid'] with the gas flow field)."""
    tic = time.time(); P = dict(P); nr = int(nr or P.get("n_cols", 16))
    H = P["geo"]["H"]; n_grid = int(solver.get("n_grid", 201)); Z = np.linspace(0, H, n_grid); N = n_grid; h = H / (N - 1)
    edges = grid_edges(nr); a = edges[1:] ** 2 - edges[:-1] ** 2; mid = 0.5 * (edges[1:] + edges[:-1])
    ore_f, chg = column_ore_factors(P, edges)
    stop = [False]
    def report(d):
        if callback is not None and callback(d) is False:
            stop[0] = True
    # ---- first guess: the whole furnace as 1-D
    if init is not None and init.get("dim") == "2D" and init.get("grid") is not None and len(init["rings"]) == nr:
        base = None; start = init
    else:
        start = None
        cb = None
        if callback is not None:
            def cb(it, Zb, prof, row):
                ok = callback(dict(ring=-1, n=nr, step=-1, it=it, Z=Zb, prof=prof, row=row))
                if ok is False: stop[0] = True
                return ok
        base = m.solve_furnace(P, init=init if (init is not None and init.get("dim") != "2D") else None, verbose=False,
                               callback=cb, drift_tol=1.5, window=15, n_grid=n_grid)
        if stop[0]:
            raise RuntimeError("Stopped by the user during the first guess (no 2-D result yet).")
    g = a.copy() if start is None else np.array(start["gas_share"])
    gas = {k: np.zeros((nr, N)) for k in ("T", "x", "y", "w", "P")}
    sol = {k: np.zeros((nr, N)) for k in m.SOLID_KEYS}
    info = [dict() for _ in range(nr)]
    for i in range(nr):
        src = base if start is None else start["rings"][i]
        for k in gas: gas[k][i] = np.interp(Z, src["Z"], src[k])
        for k in sol: sol[k][i] = np.interp(Z, src["Z"], src[k])
        info[i] = dict(z_melt=float(src["z_melt"]), z_melt_end=float(src["z_melt_end"]), m_end=float(src.get("melted_fraction", 1.0)))
        info[i]["zp"] = (info[i]["z_melt"], min(info[i]["z_melt_end"], H + 1.0))
    Fcell = (np.outer(a, np.interp(Z, base["Z"], base["F"])) if start is None else np.array(start["grid"]["Fn"]))
    nflux = None; rt_old = None; hist = []; T_hist = []; conv = False; hres = None; grid = None
    wgs = bool(P.get("wgs_rate"))
    for it in range(max_iter):
        if stop[0]:
            break
        # ---- columns: parameters (blast share g), setup, carrier for the solid sweep
        Qs, ctxs, setups = [], [], []
        for i in range(nr):
            Q = bf2d.ring_parameters(P, i, nr, ore_f, g, edges=(edges[i], edges[i + 1]))
            mb, Ws, rw, ctx = _setup(Q, min(sol["t"][i, -1], 2300.0))
            base_car = (0.79 - Q["O2_enrich"]) * 60.0 * Q["Fb"] + ctx["_phiH0"]
            car = np.maximum(Fcell[i], 1e-3 * Fcell.mean()) * (1 - gas["x"][i] - gas["y"][i]) / base_car
            Q["_xf"] = dict(Z=Z.copy(), c=np.clip(car, 0.05, 20.0), Lin=np.zeros(N), Td=gas["T"][i], xd=gas["x"][i],
                            yd=gas["y"][i], wd=gas["w"][i], Fb0=Q["Fb"])
            Qs.append(Q); ctxs.append(ctx); setups.append((mb, Ws, rw))
        # ---- 1. solids: straight down in every column
        for i in range(nr):
            prof = {k: gas[k][i] for k in ("T", "x", "y", "P", "w")}
            t0 = m.top_solid_temperature(Qs[i], gas["T"][i, 0])
            new, z1, z2, m_end = m.solids_sweep(Qs[i], Z, prof, ctxs[i], t0)
            for k, row in zip(m.SOLID_KEYS, new):
                sol[k][i] = np.clip(row, 0, 1) if k in ("fs", "fl", "fc", "fsi") else row
            zp = info[i].get("zp", (z1, z2)); b_ = float(P.get("band_relax", 0.25))   # band used for the permeability:
            info[i] = dict(z_melt=z1, z_melt_end=z2, m_end=m_end,                     # under-relaxed (it would flip-flop)
                           zp=(zp[0] + b_ * (z1 - zp[0]), zp[1] + b_ * (min(z2, H + 1.0) - zp[1])))
            Qs[i]["Fb"] = Qs[i]["_xf"]["Fb0"]; ctxs[i]["phi_H"] = ctxs[i]["_phiH0"]
            rw = m.raceway_conditions(Qs[i], t_c=min(sol["t"][i, -1], 2300.0)); setups[i] = (setups[i][0], setups[i][1], rw)
        # ---- 2. rates in every cell
        cols = [dict(Z=Z, T=gas["T"][i], P=gas["P"][i], z_melt=info[i]["z_melt"], z_melt_end=info[i]["z_melt_end"],
                     Fcell=Fcell[i]) for i in range(nr)]
        rt = _rates(cols, Qs, ctxs, gas, sol, Z)
        if rt_old is not None:                                    # sources under-relaxed (the melting front moves cell by cell)
            sr = float(P.get("source_relax", 0.5))
            for k in ("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8"):
                rt[k] = sr * rt[k] + (1 - sr) * rt_old[k]
        rt_old = rt
        for i in range(nr):
            cols[i]["rho_N"] = rt["rho_N"][i]; cols[i]["z_melt"], cols[i]["z_melt_end"] = info[i]["zp"]
        A = rt["A"]; hj = np.full(N, h); hj[0] = hj[-1] = h / 2; V = A * hj[None, :]
        R1, R3 = rt["R1"], rt["R3"]                    # R1 only in solid ore, R3 only in molten FeO (zero elsewhere)
        S = 22.4 * A * (rt["R2"] + R3 + rt["R4"] + rt["R6"] + 2 * rt["R8"])        # gas made, Nm3/hr per m
        Ftot = float(sum(st[2]["F1"] for st in setups))
        # ---- 3. pressure and gas flow field (Yagi)
        Pf, Fz, Frad, nflux = pressure_field(P, cols, Qs, A, S, edges, Ftot, nflux=nflux, inner=30 if it == 0 else 8)
        Fin = np.maximum(Fz[:, -1] - S[:, -1] * h / 2, 1e-6)
        g_new = Fin / Fin.sum(); g = 0.5 * g + 0.5 * g_new; g = g / g.sum()
        Fn = np.empty((nr, N)); Fn[:, 0] = Fz[:, 0]; Fn[:, -1] = Fz[:, -1]; Fn[:, 1:-1] = 0.5 * (Fz[:, :-1] + Fz[:, 1:])
        Fcell = relax * np.maximum(Fn, 1e-3 * np.abs(Fn).mean()) + (1 - relax) * Fcell
        gas["P"] = relax * Pf + (1 - relax) * gas["P"]
        # ---- 4. gas composition and enthalpy on the grid (upwind finite volumes)
        links = _transport(Fz, Frad, Fin, np.zeros((nr, N)), np.zeros(nr))
        inflow = links[3]; Scell = S * hj[None, :]; out = np.maximum(inflow + Scell, 1e-9)
        bx = np.array([st[2]["x1"] for st in setups]); bw = np.array([st[2]["w1"] for st in setups])
        bT = np.array([st[2]["Tm"] for st in setups])
        def solve(src, bval, extra=None):
            b = src.copy(); b[:, -1] += Fin * bval
            return _solve_scalar(links, out, extra, b)
        prodCO = 22.4 * V * (-R1 + R3 + 2 * rt["R2"] + rt["R6"] - rt["R7"] + 2 * rt["R8"])
        prodCO2 = 22.4 * V * (R1 - rt["R2"] + rt["R4"] + rt["R7"])
        x_new = np.clip(solve(prodCO, bx), 0, 1); y_new = np.clip(solve(prodCO2, np.zeros(nr)), 0, 1)
        if wgs:
            prodH2 = 22.4 * V * (-rt["R5"] + rt["R6"] + rt["R7"])
            w_new = np.clip(solve(prodH2, bw), 0, 1)
        # enthalpy per Nm3 e = rho_N C T; gas -> solid K3 (T - t), wall loss to the wall cells of each column
        rC = rt["rho_N"] * rt["C"]
        K3 = np.array([6.0 * (1 - Q["eps"]) / (Q["phi_p"] * Q["dp"]) for Q in Qs])[:, None] * rt["hp"] * V
        fw = float(P.get("wall_loss_solid", 0.0))
        Kw = np.array([[np.pi * m.diameter(z, Qs[i]["geo"]) * ctxs[i]["U"] for z in Z] for i in range(nr)]) * hj[None, :] * (1 - fw)
        src_e = K3 * sol["t"] + Kw * P["Twe"] + rt["q4g"] * V
        e = solve(src_e, rt["rho_N"][:, -1] * rt["C"][:, -1] * bT, extra=(K3 + Kw) / rC)
        T_new = e / rC
        dT_abs = np.abs(T_new - gas["T"]); change = float(dT_abs.max()); where = np.unravel_index(int(dT_abs.argmax()), dT_abs.shape)
        gas["T"] = relax * T_new + (1 - relax) * gas["T"]
        gas["x"] = relax * x_new + (1 - relax) * gas["x"]; gas["y"] = relax * y_new + (1 - relax) * gas["y"]
        gas["w"] = relax * w_new + (1 - relax) * gas["w"] if wgs else rt["w"]
        # ---- bookkeeping, convergence
        top = np.maximum(Fz[:, 0], 0)                  # share of the gas that leaves the top in another column than it entered
        lateral = float(0.5 * np.sum(np.abs(top / top.sum() - Fin / Fin.sum())))
        Ft0 = np.maximum(Fz[:, 0], 0); T0 = float(np.sum(Ft0 * gas["T"][:, 0]) / Ft0.sum())
        T_hist.append(gas["T"].copy())
        drift = float(np.mean(np.abs(T_hist[-1] - T_hist[-1 - window]))) if it >= window else np.inf
        hist.append(dict(sweep=it, change_T=change, T0=T0, x0=float(np.sum(Ft0 * gas["x"][:, 0]) / Ft0.sum()),
                         y0=float(np.sum(Ft0 * gas["y"][:, 0]) / Ft0.sum()), dp=float(Pf[0, -1] - P["P0"]),
                         lateral=lateral, drift=drift, at_col=int(where[0]), at_z=float(Z[where[1]]), z_melt=float(np.mean([c["z_melt"] for c in info]))))
        grid = dict(edges=edges, r_mid=mid, Z=Z, P=Pf, Fz=Fz, Frad=Frad, Fn=Fcell, Fin=Fin, S=S, A=A, lateral=lateral,
                    dp=float(Pf[0, -1] - P["P0"]))
        if verbose and (it % 10 == 0):
            print(f"  grid sweep {it:3d}: change {change:6.1f} K, drift {drift:6.2f} K | T0 {T0:6.1f} K | dp {grid['dp']:6.0f} | "
                  f"sideways {100 * lateral:4.1f} % | max change col {where[0]} z {Z[where[1]]:.2f} | {time.time() - tic:5.0f} s")
        report(dict(grid_sweep=it, n=nr, row=hist[-1]))
        # hearth: pig composition and hearth gas back to the shaft
        if P.get("hearth", True) and it >= window and (it % hearth_every == 0):
            res_cols = [_column_result(Qs[i], ctxs[i], *setups[i], Z, gas, sol, i, info, hist, False, 0.0) for i in range(nr)]
            tmp = bf2d.composite(P, res_cols, a); tmp.update(dim="2D", rings=res_cols)
            hres = bh.hearth_for(P, tmp, "analyse")
            bh.couple(P, hres, relax=0.7 if P.get("heat_method") == "coupled" else 1.0)
        if drift < drift_tol and it >= 2 * window:
            conv = True
            break
    # ---- result in the form of the ring model
    sec = time.time() - tic
    res_cols = [_column_result(Qs[i], ctxs[i], *setups[i], Z, gas, sol, i, info, hist, conv, sec) for i in range(nr)]
    res = bf2d.composite(P, res_cols, a)
    res["F"] = sum(r["F"] for r in res_cols)
    if P.get("hearth", True):
        tmp = dict(res); tmp.update(dim="2D", rings=res_cols)
        hres = bh.hearth_for(P, tmp, "analyse")
    res.update(dim="2D", method="yagi_grid", gas_flow="grid", rings=res_cols, area_share=a, gas_share=g, ore_factor=ore_f,
               charging=chg, r_out=edges[1:], r_mid=mid, split_history=hist, profile=P.get("oc_profile", "uniform"),
               strength=P.get("oc_strength", 0.2), stopped=stop[0], workers=1, split_converged=conv,
               seconds_total=sec, mode="analyse", grid=grid, history=pd.DataFrame(hist))
    if hres is not None:
        res["hearth"] = hres
    return res


def solve_yagi_estimate(P, callback=None, verbose=True, **solver):
    """Estimate mode: the charge is found with the 1-D model + hearth, then the grid is solved with that charge."""
    s1 = {k: v for k, v in solver.items() if k not in ("nr", "init", "max_iter", "relax", "hearth_every", "window")}
    cb1 = None
    if callback is not None:
        def cb1(it, Z, prof, row):
            return callback(dict(ring=-1, n=0, step=-1, it=it, Z=Z, prof=prof, row=row))
    r1 = bh.solve_1d_with_hearth(P, mode="estimate", callback=cb1, verbose=False, **s1)
    if r1.get("stopped"):
        raise RuntimeError("Stopped by the user during the charge search (no 2-D result yet).")
    P2 = dict(r1["P_used"]); P2["_estimate"] = True
    res = solve_yagi(P2, callback=callback, verbose=verbose, init=r1, **solver)
    res.update(mode="estimate", estimate_1d=dict(W_ore=P2["W_ore"], W_coke=P2["W_coke"], outer=r1.get("outer")),
               outer=r1.get("outer"))
    return res
