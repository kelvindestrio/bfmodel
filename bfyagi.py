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


def deadman_mask(P, Z, mid):
    """Cells of the dead zone (deadman): a cone of coke at the bottom centre that the solids do not pass through
    (Yagi 1982, Fig. 8a). Radius dm_radius (r/R) at the tuyere level, top dm_height (m) above it."""
    nr, N = len(mid), len(Z)
    if not P.get("deadman", True):
        return np.zeros((nr, N), bool)
    hd = float(P.get("dm_height", 3.0)); rd = min(float(P.get("dm_radius", 0.5)), 0.8)
    if hd <= 0 or rd <= 0:
        return np.zeros((nr, N), bool)
    lim = rd * np.clip((Z - (Z[-1] - hd)) / hd, 0.0, None)
    return mid[:, None] < lim[None, :]


def solid_flow(P, edges, Z, dead):
    """Solids as potential flow (Yagi 1982, Eqs. 19-20): div v = 0, v = -grad(phi), no flow through the wall and the
    dead zone, even descent at the stock line, out at the tuyere level outside the dead zone. Finite volumes on the
    same grid. Returns the solid stream function at the column edges psi (nr+1, N) (share of the solids inside), the
    stream-tube borders xi (nr+1, N) (tube k starts as column k at the top), the tube areas A (nr, N) and the fluxes."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    nr, N = dead.shape; geo = P["geo"]; h = float(Z[1] - Z[0])
    R = np.array([m.diameter(z, geo) / 2 for z in Z]); e2 = edges ** 2; a = e2[1:] - e2[:-1]
    A = np.pi * R[None, :] ** 2 * a[:, None]
    rm = 0.5 * (edges[1:] + edges[:-1]); rb = edges[1:-1]
    live = ~dead
    Cax = 0.5 * (A[:, :-1] + A[:, 1:]) / h * (live[:, :-1] & live[:, 1:])
    Crad = (2 * np.pi * rb[:, None] * h / (rm[1:] - rm[:-1])[:, None]) * np.ones((1, N)) * (live[:-1] & live[1:])
    Cb = np.where(live[:, -1], A[:, -1] / (h / 2), 0.0)
    idx = np.arange(nr * N).reshape(nr, N)
    d = np.zeros((nr, N)); rows, cols, vals = [], [], []
    def link(i1, i2, c):
        rows.extend([i1.ravel(), i2.ravel()]); cols.extend([i2.ravel(), i1.ravel()]); vals.extend([-c.ravel(), -c.ravel()])
    d[:, :-1] += Cax; d[:, 1:] += Cax; link(idx[:, :-1], idx[:, 1:], Cax)
    d[:-1] += Crad; d[1:] += Crad; link(idx[:-1], idx[1:], Crad)
    d[:, -1] += Cb
    d = np.where(live, d, 1.0)                                   # dead cells: phi = 0, no links
    b = np.zeros((nr, N)); b[:, 0] = a * np.where(live[:, 0], 1.0, 0.0)
    M = coo_matrix((np.concatenate(vals + [d.ravel()]), (np.concatenate(rows + [idx.ravel()]),
                    np.concatenate(cols + [idx.ravel()]))), shape=(nr * N, nr * N)).tocsr()
    phi = spsolve(M, b.ravel()).reshape(nr, N)
    Fd = Cax * (phi[:, :-1] - phi[:, 1:])                         # down through face j+1/2
    Fr = Crad * (phi[:-1] - phi[1:])                              # outward, column i -> i+1
    Fn = np.empty((nr, N)); Fn[:, 0] = b[:, 0]; Fn[:, -1] = Cb * phi[:, -1]; Fn[:, 1:-1] = 0.5 * (Fd[:, :-1] + Fd[:, 1:])
    Fn = np.maximum(Fn, 0.0)
    psi = np.vstack([np.zeros(N), np.cumsum(Fn, axis=0)]) / np.maximum(Fn.sum(axis=0), 1e-12)
    xi2 = np.zeros((nr + 1, N)); q = e2.copy(); q[0] = 1e-9; q[-1] = 1.0
    for j in range(N):
        ps = psi[:, j] + 1e-12 * np.arange(nr + 1)
        xi2[:, j] = np.interp(q, ps, e2)
    xi2[-1] = 1.0
    xi2 = np.maximum.accumulate(xi2, axis=0)
    At = np.pi * R[None, :] ** 2 * np.maximum(xi2[1:] - xi2[:-1], 1e-4 * a[:, None])
    return dict(psi=psi, xi=np.sqrt(xi2), A=At, Fd=Fd, Fr=Fr, Fn=Fn, dead=dead)


def layer_ore_fraction(P, edges, Z, sf, ore_f, sub=4):
    """Ore share of every cell from the layer structure (Yagi: each element is ore or coke). Each charge lays a coke
    layer, then an ore layer, with the burden surface shape of the charging model (bfcharge); the layers move down
    with the solids along the stream tubes, so they bend around the dead zone. The period is one charge (even
    descent); the ore share along the radius follows the burden profile of the run."""
    import bfcharge
    nr, N = sf["A"].shape; geo = P["geo"]; Rt = geo["D_throat"] / 2; mid = 0.5 * (edges[1:] + edges[:-1])
    cp = bfcharge.profile_for(P); T_per = float(cp["mean_thickness"]) * float(P.get("layer_scale", 1.0))
    s0 = float(np.max(cp["surface"])) - np.asarray(cp["surface"])               # depth of the surface below its top
    vol = P["bed_volumes"]; tot = sum(vol.values())
    v_ore = sum(vol.get(k, 0.0) for k in bf2d.ORE_VOLS) / tot
    fo_top = np.clip(v_ore * ore_f, 0.0, 0.98)                                  # ore share of a charge, per column
    h = float(Z[1] - Z[0])
    # volume depth along each tube: depth at the stock line that holds the same volume
    At = sf["A"]; dep = np.concatenate([np.zeros((nr, 1)), np.cumsum(0.5 * (At[:, 1:] + At[:, :-1]) * h, axis=1)], axis=1) / At[:, :1]
    xi = sf["xi"]; fo = np.zeros((nr, N))
    for j in range(N):
        for ss in range(sub):
            zz = Z[j] + h * ((ss + 0.5) / sub - 0.5)
            jj = min(max(zz / h, 0.0), N - 1.0001); j0 = int(jj); w = jj - j0
            xb2 = (1 - w) * xi[:, j0] ** 2 + w * xi[:, j0 + 1] ** 2
            dd = (1 - w) * dep[:, j0] + w * dep[:, j0 + 1]
            for i in range(nr):
                x2 = mid[i] ** 2
                k = int(np.clip(np.searchsorted(xb2, x2) - 1, 0, nr - 1))
                u = (x2 - xb2[k]) / max(xb2[k + 1] - xb2[k], 1e-9)
                if not (0.0 <= u <= 1.0):                                       # inside the dead zone: coke
                    continue
                xt = np.sqrt(edges[k] ** 2 + u * (edges[k + 1] ** 2 - edges[k] ** 2))
                ph = ((dd[k] - np.interp(xt, cp["r_norm"], s0)) / T_per) % 1.0
                fo[i, j] += (ph < float(np.interp(xt, mid, fo_top))) / sub
    return fo


def cell_perm(P, n_mag, rho_N, T, Pk, fo, fcz, fdr, f_soft=None):
    """Yagi's a0 = |G| / |grad p| from Ergun's equation in every cell (vectorial form, Eq. 1): ore and coke layers
    inside a cell are in series upward and side by side sideways; the ore part is lumpy, cohesive (voidage
    cz_voidage) or already dripped (coke)."""
    eps = float(P["eps"]); mu = m.gas_viscosity(T); rho = m.gas_density_actual(rho_N, T, Pk / m.P_ATM)
    def one(e, dp):
        G = rho_N * np.maximum(n_mag, 1e-6); Re = dp * G / mu; Jk = 1.75 + 150.0 * (1 - e) / Re
        return n_mag / np.maximum(Jk * (1 - e) * G ** 2 / (m.GC * e ** 3 * dp * rho), 1e-12)
    e_ore = float(P.get("eps_ore", eps)); e_cz = float(P.get("cz_voidage", 0.10))
    if f_soft is not None:                                   # v8.5: ore layers close gradually while they soften
        e_ore = e_ore - (e_ore - e_cz) * np.clip(f_soft, 0.0, 1.0)
    a_ol = one(e_ore, P["dp_ore"]); a_c = one(float(P.get("eps_coke", eps)), P["dc"])
    a_oc = one(e_cz, P["dp_ore"])
    fm = np.clip(1.0 - fcz - fdr, 0.0, 1.0)
    ore_z = 1.0 / (fm / a_ol + fcz / a_oc + fdr / a_c); ore_r = fm * a_ol + fcz * a_oc + fdr * a_c
    az = 1.0 / (fo / ore_z + (1 - fo) / a_c); ar = fo * ore_r + (1 - fo) * a_c
    return az, ar


def pressure_field(P, edges, Z, A, S, Ftot, perm, nflux=None, inner=8):
    """Yagi's 2-D gas flow on the grid: Ergun (linearised, a0 from the last flow) + continuity with the gas made by
    the reactions. Top: P0; tuyere level: one common pressure. Returns P (nr, N), up-flow through the faces
    Fz (nr, N-1), sideways flow Frad (nr-1, N) (column i -> i+1) and |G| per cell."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    nr, N = A.shape; h = float(Z[1] - Z[0]); P0 = float(P["P0"])
    Rz = np.array([m.diameter(z, P["geo"]) / 2 for z in Z])
    rm = 0.5 * (edges[1:] + edges[:-1]); rb = edges[1:-1]
    face = 2 * np.pi * rb[:, None] * Rz[None, :] * h
    ni = N - 2; nu = nr * ni + 1; ib = nu - 1
    I = np.arange(nr)[:, None] * ni + (np.arange(1, N - 1)[None, :] - 1)
    for it in range(inner):
        az, ar = perm(nflux)
        Cax = 0.5 * (A[:, :-1] + A[:, 1:]) * 2 * az[:, :-1] * az[:, 1:] / np.maximum(az[:, :-1] + az[:, 1:], 1e-30) / h
        hm = 2 * ar[:-1] * ar[1:] / np.maximum(ar[:-1] + ar[1:], 1e-30)
        Crad = face * hm / ((rm[1:] - rm[:-1])[:, None] * Rz[None, :])
        rows, colsI, vals = [], [], []; b = np.zeros(nu)
        def add(r_, c_, v_):
            rows.append(np.ravel(r_)); colsI.append(np.ravel(c_)); vals.append(np.ravel(v_))
        up = Cax[:, 0:N - 2]; dn = Cax[:, 1:N - 1]
        add(I, I, up + dn); b[I.ravel()] += (S[:, 1:N - 1] * h).ravel(); b[I[:, 0]] += up[:, 0] * P0
        add(I[:, 1:], I[:, :-1], -up[:, 1:]); add(I[:, :-1], I[:, 1:], -dn[:, :-1]); add(I[:, -1], np.full(nr, ib), -dn[:, -1])
        cr = Crad[:, 1:N - 1]
        add(I[:-1], I[:-1], cr); add(I[1:], I[1:], cr); add(I[:-1], I[1:], -cr); add(I[1:], I[:-1], -cr)
        cb = Cax[:, N - 2]
        add(np.full(nr, ib), np.full(nr, ib), cb); add(np.full(nr, ib), I[:, -1], -cb)
        b[ib] += Ftot + float(np.sum(S[:, N - 1]) * h / 2)
        M = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(colsI))), shape=(nu, nu)).tocsr()
        sol = spsolve(M, b)
        Pf = np.empty((nr, N)); Pf[:, 0] = P0; Pf[:, -1] = sol[ib]; Pf[:, 1:-1] = sol[I]
        Fz = Cax * (Pf[:, 1:] - Pf[:, :-1])
        Frad = Crad * (Pf[:-1] - Pf[1:]); Frad[:, 0] = 0.0; Frad[:, -1] = 0.0
        Fn = np.empty((nr, N)); Fn[:, 0] = Fz[:, 0]; Fn[:, -1] = Fz[:, -1]; Fn[:, 1:-1] = 0.5 * (Fz[:, :-1] + Fz[:, 1:])
        q = np.abs(Frad) / face; qr = np.zeros((nr, N)); qr[:-1] += 0.5 * q; qr[1:] += 0.5 * q
        new = np.hypot(Fn / A, qr); new = np.maximum(new, 1e-3 * new.mean())
        if nflux is None:
            nflux = new; continue
        ch = float(np.max(np.abs(new - nflux) / nflux)); nflux = 0.5 * nflux + 0.5 * new
        if ch < 2e-3:
            break
    return Pf, Fz, Frad, nflux


def _overlap(xi, edges):
    """Share of every grid cell covered by every solid stream tube: (nt, nr, N)."""
    e2 = edges ** 2; x2 = xi ** 2
    lo = np.maximum(x2[:-1, None, :], e2[None, :-1, None]); hi = np.minimum(x2[1:, None, :], e2[None, 1:, None])
    return np.clip(hi - lo, 0.0, None) / (e2[1:] - e2[:-1])[None, :, None]


def _tube_rates(Q, ctx, Z, gas_t, sol_t, z1):
    """Rates and heat terms along one stream tube (smooth melting front)."""
    N = len(Z); h = float(Z[1] - Z[0]); keys = ("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "hp", "q4g")
    out = {k: np.zeros(N) for k in keys}; out["phi"] = np.zeros(N)
    for j, z in enumerate(Z):
        phi = min(max((z + h / 2 - z1) / h, 0.0), 1.0)
        s = [gas_t["T"][j], sol_t["t"][j], min(sol_t["fs"][j], 1.0), min(sol_t["fl"][j], 1.0), gas_t["x"][j],
             max(gas_t["y"][j], 0.0), sol_t["rhob"][j], gas_t["P"][j], gas_t["w"][j], sol_t["fc"][j], sol_t["fsi"][j]]
        exs = [(1.0 - phi, m.balance_equations(z, s, False, ctx, Q, extra=True)[1])] if phi < 1.0 else []
        if phi > 0.0:
            exs.append((phi, m.balance_equations(z, s, True, ctx, Q, extra=True)[1]))
        for k in keys:
            out[k][j] = sum(wt * ex[k] for wt, ex in exs)
        out["phi"][j] = phi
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
    """Solve the r-z grid model (v8.3). Returns a 2-D result: columns of the grid in res['rings'] (for the tables and
    the 1-D style plots) and the whole field in res['grid'] (mesh, layers, dead zone, solid and gas flow)."""
    tic = time.time(); P = dict(P); nr = int(nr or P.get("n_cols", 16)); geo = P["geo"]
    H = geo["H"]; n_grid = int(P.get("grid_rows") or solver.get("n_grid", 201)); Z = np.linspace(0, H, n_grid); N = n_grid; h = H / (N - 1)
    edges = grid_edges(nr); a = edges[1:] ** 2 - edges[:-1] ** 2; mid = 0.5 * (edges[1:] + edges[:-1])
    ore_f, chg = column_ore_factors(P, edges)
    Rz = np.array([m.diameter(z, geo) / 2 for z in Z]); Acell = np.pi * Rz[None, :] ** 2 * a[:, None]
    hj = np.full(N, h); hj[0] = hj[-1] = h / 2; V = Acell * hj[None, :]
    # ---- fixed structure: dead zone, solid flow (stream tubes), ore and coke layers
    dead = deadman_mask(P, Z, mid); sf = solid_flow(P, edges, Z, dead); xi = sf["xi"]; At = sf["A"]
    ov = _overlap(xi, edges); covered = ov.sum(axis=0)                         # (tube, column, height)
    xic = np.sqrt(0.5 * (xi[:-1] ** 2 + xi[1:] ** 2))                           # tube centre lines (r/R)
    fo = layer_ore_fraction(P, edges, Z, sf, ore_f) if P.get("layers", True) else \
        np.outer(np.clip(ore_f * sum(P["bed_volumes"].get(k, 0) for k in bf2d.ORE_VOLS) / sum(P["bed_volumes"].values()), 0, 1), np.ones(N))
    zr = H - float(P.get("raceway_zone", 0.3))
    part = lambda lo_, hi_: np.clip((np.minimum(Z + h / 2, hi_) - np.maximum(Z - h / 2, lo_)) / h, 0.0, 1.0)
    stop = [False]
    def report(d):
        if callback is not None and callback(d) is False:
            stop[0] = True
    # ---- first guess: a previous grid result, a ring result (v9: mapped onto the columns), or the whole furnace as 1-D
    start = init if (init is not None and init.get("grid") is not None and len(init["rings"]) == nr
                     and len(init["rings"][0]["Z"]) == N) else None
    rstart = init if (start is None and init is not None and init.get("dim") == "2D" and init.get("grid") is None) else None
    base = None
    if start is None and rstart is None:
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
    gas = {k: np.zeros((nr, N)) for k in ("T", "x", "y", "w", "P")}
    solt = {k: np.zeros((nr, N)) for k in m.SOLID_KEYS}                         # solids along the tubes
    tinfo = []
    if rstart is not None:                                  # ring profiles -> grid columns (by radius)
        rm = np.asarray(rstart["r_mid"]); rr = rstart["rings"]
        for k in list(gas) + list(solt):
            V_ = np.array([np.interp(Z, q["Z"], q[k]) for q in rr])
            for j in range(N):
                (gas if k in gas else solt)[k][:, j] = np.interp(mid, rm, V_[:, j])
        zm = np.interp(mid, rm, [q["z_melt"] for q in rr]); ze = np.interp(mid, rm, [min(q["z_melt_end"], H + 1.0) for q in rr])
        tinfo = [dict(z_melt=float(zm[i]), z_melt_end=float(ze[i]), m_end=1.0) for i in range(nr)]
        Ar = np.array([[m.area(z, q["P_used"]["geo"]) for z in Z] for q in rr])
        flux = np.array([np.interp(Z, q["Z"], q["F"]) for q in rr]) / Ar
        Fcell = np.array([[np.interp(mid[i], rm, flux[:, j]) for j in range(N)] for i in range(nr)]) * Acell
    else:
        for i in range(nr):
            src = base if start is None else start["rings"][i]
            for k in gas: gas[k][i] = np.interp(Z, src["Z"], src[k])
            for k in solt: solt[k][i] = np.interp(Z, src["Z"], src[k])
            tinfo.append(dict(z_melt=float(src["z_melt"]), z_melt_end=float(src["z_melt_end"]), m_end=float(src.get("melted_fraction", 1.0))))
        Fcell = (np.outer(a, np.interp(Z, base["Z"], base["F"])) if start is None else np.array(start["grid"]["Fn"]))
    nflux = None; rt_old = None; t_perm = None; hist = []; T_hist = []; conv = False; hres = None; grid = None
    wgs = bool(P.get("wgs_rate")); g = a.copy()
    rkeys = ("R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "q4g")
    for it in range(max_iter):
        if stop[0]:
            break
        Pf_ = dict(P)
        t_bot = float(np.sum(a * solt["t"][:, -1]))
        rwA = m.raceway_conditions(Pf_, t_c=min(t_bot, 2300.0)); Ftot = float(rwA["F1"])
        hrat = rwA["w1"] / max(rwA["w1"] + rwA["z1"], 1e-9)                      # H2 + H2O share of (N2 + H2 + H2O)
        U = m.wall_heat_transfer_coefficient(P, max(float(gas["T"][:, 0].mean()), 400.0), rwA["Tm"])
        # ---- 1. solids along every stream tube
        Qs, ctxs = [], []; rts = []
        for k in range(nr):
            Q = bf2d.ring_parameters(P, k, nr, ore_f, g, edges=(edges[k], edges[k + 1]))
            Q["geo"] = dict(Q["geo"], _A=(Z.copy(), At[k].copy()))
            mb, Ws, rw, ctx = _setup(Q, min(solt["t"][k, -1], 2300.0))
            gt = {q: np.array([np.interp(xic[k, j], mid, gas[q][:, j]) for j in range(N)]) for q in gas}
            nd = np.array([np.interp(xic[k, j], mid, Fcell[:, j] / Acell[:, j]) for j in range(N)])
            base_car = (0.79 - Q["O2_enrich"]) * 60.0 * Q["Fb"] + ctx["_phiH0"]
            car = np.maximum(nd, 1e-3 * nd.mean()) * At[k] * (1 - gt["x"] - gt["y"]) / base_car
            Q["_xf"] = dict(Z=Z.copy(), c=np.clip(car, 0.02, 50.0), Lin=np.zeros(N), Td=gt["T"], xd=gt["x"], yd=gt["y"],
                            wd=gt["w"], Fb0=Q["Fb"])
            t0 = m.top_solid_temperature(Q, gt["T"][0])
            new, z1, z2, m_end = m.solids_sweep(Q, Z, gt, ctx, t0)
            for q, row in zip(m.SOLID_KEYS, new):
                solt[q][k] = np.clip(row, 0, 1) if q in ("fs", "fl", "fc", "fsi") else row
            Q["Fb"] = Q["_xf"]["Fb0"]; ctx["phi_H"] = ctx["_phiH0"]
            tinfo[k] = dict(z_melt=z1, z_melt_end=z2, m_end=m_end)
            r_ = _tube_rates(Q, ctx, Z, gt, {q: solt[q][k] for q in solt}, z1)
            r_["K3"] = 6.0 * (1 - Q["eps"]) / (Q["phi_p"] * Q["dp"]) * r_["hp"]
            Qs.append(Q); ctxs.append(ctx); rts.append(r_)
        RT = {q: np.array([r_[q] for r_ in rts]) for q in rkeys + ("K3", "phi")}
        if rt_old is not None:                                    # reaction sources under-relaxed (moving melting front)
            sr = float(P.get("source_relax", 0.5))
            for q in rkeys: RT[q] = sr * RT[q] + (1 - sr) * rt_old[q]
        rt_old = {q: RT[q].copy() for q in rkeys}
        # ---- 2. tubes -> grid cells
        cell = {q: np.einsum("kij,kj->ij", ov, RT[q]) for q in rkeys}
        K3c = np.einsum("kij,kj->ij", ov, RT["K3"]); K3t = np.einsum("kij,kj->ij", ov, RT["K3"] * solt["t"])
        fcz_t = np.array([part(c["z_melt"], min(c["z_melt_end"], zr)) for c in tinfo])
        fdr_t = np.clip(np.array([part(c["z_melt_end"], 1e9) for c in tinfo]) + part(zr, 1e9)[None, :], 0, 1)
        fcz = np.einsum("kij,kj->ij", ov, fcz_t); fdr = np.clip(np.einsum("kij,kj->ij", ov, fdr_t) + (1 - covered), 0, 1 - fcz)
        S = 22.4 * Acell * (cell["R2"] + cell["R3"] + cell["R4"] + cell["R6"] + 2 * cell["R8"])
        f_soft = None
        if P.get("cz_mode", "graded") == "graded":           # v8.5: cohesive zone from softening (t_soften) to melting
            t_cell = np.where(covered > 1e-6, np.einsum("kij,kj->ij", ov, solt["t"]) / np.maximum(covered, 1e-12), 0.0)
            t_perm = t_cell if t_perm is None else t_perm + float(P.get("band_relax", 0.25)) * (t_cell - t_perm)
            ts_, tm_ = float(P.get("t_soften", 1373.0)), float(P["t_melt"])
            f_soft = np.clip((t_perm - ts_) / max(tm_ - ts_, 1.0), 0.0, 1.0)
        # gas properties in every cell
        x_, y_ = gas["x"], np.maximum(gas["y"], 0.0); hH = hrat * (1 - x_ - y_)
        if not wgs:
            Kq = m.K7(gas["T"]); gas["w"] = Kq * x_ * hH / np.maximum(Kq * x_ + y_, 1e-9)
        v_ = np.maximum(hH - gas["w"], 0.0)
        rho_N = m.gas_density_normal(x_, y_, gas["w"], v_); C = m.gas_specific_heat(gas["T"], x_, y_, gas["w"], v_)[0]
        # ---- 3. pressure and gas flow field (Yagi)
        perm = lambda nf: cell_perm(P, nf if nf is not None else np.maximum(Fcell / Acell, 1.0), rho_N, gas["T"], gas["P"], fo, fcz, fdr, f_soft)
        Pf, Fz, Frad, nflux = pressure_field(P, edges, Z, Acell, S, Ftot, perm, nflux=nflux, inner=30 if it == 0 else 8)
        Fin = np.maximum(Fz[:, -1] - S[:, -1] * h / 2, 1e-6)
        Fn = np.empty((nr, N)); Fn[:, 0] = Fz[:, 0]; Fn[:, -1] = Fz[:, -1]; Fn[:, 1:-1] = 0.5 * (Fz[:, :-1] + Fz[:, 1:])
        Fcell = relax * np.maximum(Fn, 1e-3 * np.abs(Fn).mean()) + (1 - relax) * Fcell
        gas["P"] = relax * Pf + (1 - relax) * gas["P"]
        # ---- 4. gas composition and enthalpy on the grid (upwind finite volumes)
        links = _transport(Fz, Frad, Fin, np.zeros((nr, N)), np.zeros(nr))
        out = np.maximum(links[3] + S * hj[None, :], 1e-9)
        def solve(src, bval, extra=None):
            b = src.copy(); b[:, -1] += Fin * bval
            return _solve_scalar(links, out, extra, b)
        R1, R3 = cell["R1"], cell["R3"]
        prodCO = 22.4 * V * (-R1 + R3 + 2 * cell["R2"] + cell["R6"] - cell["R7"] + 2 * cell["R8"])
        prodCO2 = 22.4 * V * (R1 - cell["R2"] + cell["R4"] + cell["R7"])
        x_new = np.clip(solve(prodCO, np.full(nr, rwA["x1"])), 0, 1); y_new = np.clip(solve(prodCO2, np.zeros(nr)), 0, 1)
        if wgs:
            w_new = np.clip(solve(22.4 * V * (-cell["R5"] + cell["R6"] + cell["R7"]), np.full(nr, rwA["w1"])), 0, 1)
        rC = rho_N * C
        fw = float(P.get("wall_loss_solid", 0.0))
        Kw = np.zeros((nr, N)); Kw[-1] = 2 * np.pi * Rz * U * hj * (1 - fw)              # wall loss: wall cells only
        e = solve(K3t * V + Kw * P["Twe"] + cell["q4g"] * V, rC[:, -1] * rwA["Tm"], extra=(K3c * V + Kw) / rC)
        T_new = e / rC
        dT_abs = np.abs(T_new - gas["T"]); change = float(dT_abs.max()); where = np.unravel_index(int(dT_abs.argmax()), dT_abs.shape)
        gas["T"] = relax * T_new + (1 - relax) * gas["T"]
        gas["x"] = relax * x_new + (1 - relax) * gas["x"]; gas["y"] = relax * y_new + (1 - relax) * gas["y"]
        if wgs: gas["w"] = relax * w_new + (1 - relax) * gas["w"]
        # ---- bookkeeping, convergence
        top = np.maximum(Fz[:, 0], 0)
        lateral = float(0.5 * np.sum(np.abs(top / top.sum() - Fin / Fin.sum())))
        T0 = float(np.sum(top * gas["T"][:, 0]) / top.sum())
        T_hist.append(gas["T"].copy())
        drift = float(np.mean(np.abs(T_hist[-1] - T_hist[-1 - window]))) if it >= window else np.inf
        hist.append(dict(sweep=it, change_T=change, T0=T0, x0=float(np.sum(top * gas["x"][:, 0]) / top.sum()),
                         y0=float(np.sum(top * gas["y"][:, 0]) / top.sum()), dp=float(Pf[0, -1] - P["P0"]),
                         lateral=lateral, drift=drift, at_col=int(where[0]), at_z=float(Z[where[1]]),
                         z_melt=float(np.mean([c["z_melt"] for c in tinfo]))))
        g_ = Fin / Fin.sum()
        grid = dict(edges=edges, r_mid=mid, Z=Z, P=Pf, Fz=Fz, Frad=Frad, Fn=Fcell, Fin=Fin, S=S, A=Acell, lateral=lateral,
                    dp=float(Pf[0, -1] - P["P0"]), dead=dead, fo=fo, fcz=fcz, fdr=fdr,
                    f_soft=(f_soft if f_soft is not None else np.zeros_like(fo)), xi_tubes=xi, A_tubes=At,
                    psi_solid=sf["psi"], Fs_down=sf["Fd"], Fs_out=sf["Fr"], Fs_node=sf["Fn"], method="v8.3")
        if verbose and (it % 10 == 0):
            print(f"  grid sweep {it:3d}: change {change:6.1f} K, drift {drift:6.2f} K | T0 {T0:6.1f} K | dp {grid['dp']:6.0f} | "
                  f"gas changing column {100 * lateral:4.1f} % | max change col {where[0]} z {Z[where[1]]:.2f} | {time.time() - tic:5.0f} s")
        report(dict(grid_sweep=it, n=nr, row=hist[-1]))
        if P.get("hearth", True) and it >= window and (it % hearth_every == 0):
            cols = _columns(P, nr, ore_f, a, edges, Z, gas, solt, ov, covered, RT["phi"], tinfo, hist, False, 0.0, Fcell)
            tmp = bf2d.composite(P, cols, a); tmp.update(dim="2D", rings=cols)
            hres = bh.hearth_for(P, tmp, "analyse")
            bh.couple(P, hres, relax=0.7 if P.get("heat_method") == "coupled" else 1.0)
        if drift < drift_tol and it >= 2 * window:
            conv = True
            break
    sec = time.time() - tic
    cols = _columns(P, nr, ore_f, a, edges, Z, gas, solt, ov, covered, RT["phi"], tinfo, hist, conv, sec, Fcell)
    res = bf2d.composite(P, cols, a)
    res["F"] = sum(r["F"] for r in cols)
    if P.get("hearth", True):
        tmp = dict(res); tmp.update(dim="2D", rings=cols)
        hres = bh.hearth_for(P, tmp, "analyse")
    grid["tubes"] = dict(xi_centre=xic, t=solt["t"].copy(), fs=solt["fs"].copy(), z_melt=[c["z_melt"] for c in tinfo],
                         z_melt_end=[c["z_melt_end"] for c in tinfo])
    res.update(dim="2D", method="yagi_grid", gas_flow="grid", rings=cols, area_share=a, gas_share=g_, ore_factor=ore_f,
               charging=chg, r_out=edges[1:], r_mid=mid, split_history=hist, profile=P.get("oc_profile", "uniform"),
               strength=P.get("oc_strength", 0.2), stopped=stop[0], workers=1, split_converged=conv,
               seconds_total=sec, mode="analyse", grid=grid, history=pd.DataFrame(hist),
               start=(f"ring result ({len(rstart['rings'])} rings)" if rstart is not None
                      else ("previous grid result" if start is not None else "1-D")))
    if hres is not None:
        res["hearth"] = hres
    return res


def _columns(P, nr, ore_f, a, edges, Z, gas, solt, ov, covered, phi_t, tinfo, hist, conv, sec, Fcell):
    """Results per grid column (gas of the column cells, solids from the stream tubes that cross them)."""
    N = len(Z); cov = np.maximum(covered, 1e-12); has = covered > 1e-6
    sol = {}
    for q in m.SOLID_KEYS:
        v = np.einsum("kij,kj->ij", ov, solt[q]) / cov
        sol[q] = np.where(has, v, solt[q][0][None, :])           # dead zone cells: the innermost tube at that height
    mel = np.where(has, np.einsum("kij,kj->ij", ov, phi_t) / cov, 1.0)
    endi = np.array([(Z >= c["z_melt_end"]).astype(float) for c in tinfo])
    end = np.where(has, np.einsum("kij,kj->ij", ov, endi) / cov, 0.0)
    H = float(Z[-1]); cols = []
    for i in range(nr):
        Q = bf2d.ring_parameters(P, i, nr, ore_f, a, edges=(edges[i], edges[i + 1]))
        mb, Ws, rw, ctx = _setup(Q, min(sol["t"][i, -1], 2300.0))
        zm = float(Z[np.argmax(mel[i] >= 0.5)]) if np.any(mel[i] >= 0.5) else H + 1.0
        ze = float(Z[np.argmax(end[i] >= 0.5)]) if np.any(end[i] >= 0.5) else H + 1.0
        info = [None] * nr; info[i] = dict(z_melt=zm, z_melt_end=ze, m_end=float(mel[i, -1]))
        base_car = (0.79 - Q["O2_enrich"]) * 60.0 * Q["Fb"] + ctx["_phiH0"]
        car = np.maximum(Fcell[i], 1e-6) * (1 - gas["x"][i] - gas["y"][i]) / base_car
        Q["_xf"] = dict(Z=Z.copy(), c=np.clip(car, 0.02, 50.0), Lin=np.zeros(N), Td=gas["T"][i], xd=gas["x"][i], yd=gas["y"][i],
                        wd=gas["w"][i], Fb0=Q["Fb"])
        cols.append(_column_result(Q, ctx, mb, Ws, rw, Z, gas, sol, i, info, hist, conv, sec))
    return cols


def solve_v9(P, mode="analyse", callback=None, verbose=True, n_rings=None, nr=None, max_iter=500, ring_split=4, init=None,
             steps_max_iter=None, **solver):
    """v9: the 2-D grid model solved in three steps, each one the start of the next:
      1. 1-D shaft + hearth (in Estimate mode it also finds the ore and coke rates),
      2. 2-D rings (n_rings, default 8): the radial shape (centre hotter, softening line higher in the centre),
      3. 2-D Yagi grid (nr columns x grid_rows rows), started from the ring profiles: the final result.
    The final answer is that of step 3 (the earlier steps only give it a good start). All three results are kept in
    res['steps'] = {'1D': ..., 'rings': ...} so they can be compared with the same inputs.
    init: a previous v9 result (warm start of all three steps) or a 1-D result (start of step 1)."""
    prev = init.get("steps") if (init is not None and init.get("steps")) else None
    i1 = prev["1D"] if prev else (init if (init is not None and init.get("dim") != "2D") else None)
    tic = time.time(); P = dict(P); n_rings = int(n_rings or P.get("yagi_start_rings", 8))
    s1 = {k: v for k, v in solver.items() if k in ("n_grid", "drift_tol", "window")}
    if steps_max_iter: s1["max_iter"] = int(steps_max_iter)          # sweeps per 1-D solve in steps 1 and 2 (tests)
    def stage(i, text):
        if callback is not None and callback(dict(stage=i, text=text)) is False:
            raise RuntimeError("Stopped by the user.")
        if verbose: print(f"== step {i}/3: {text} ({time.time() - tic:.0f} s)")
    def cb1(it, Z, prof, row):
        return None if callback is None else callback(dict(ring=-1, n=0, step=-1, it=it, Z=Z, prof=prof, row=row))
    # 1. 1-D + hearth
    stage(1, "1-D model with the hearth")
    r1 = bh.solve_1d_with_hearth(P, mode=mode, init=i1, callback=cb1 if callback else None, verbose=False, **s1)
    if r1.get("stopped"):
        raise RuntimeError("Stopped by the user during the 1-D step (no 2-D result yet).")
    P1 = dict(r1["P_used"])
    if mode == "estimate": P1["_estimate"] = True
    # 2. rings
    stage(2, f"2-D rings ({n_rings} rings)")
    i2 = prev["rings"] if (prev and len(prev["rings"]["rings"]) == n_rings) else r1
    r2 = bf2d.solve_2d(dict(P1, gas_flow="split"), n=n_rings, max_split=ring_split, verbose=False, init=i2,
                       callback=callback, **s1)
    if r2.get("stopped"):
        raise RuntimeError("Stopped by the user during the ring step (no grid result yet).")
    P2 = dict(r2["P_used"]); P2["gas_flow"] = "split"
    # 3. Yagi grid
    stage(3, f"2-D Yagi grid ({int(nr or P2.get('n_cols', 32))} columns × {int(P2.get('grid_rows') or s1.get('n_grid', 201))} rows)")
    i3 = init if (prev and init.get("grid") is not None and len(init["rings"]) == int(nr or P2.get("n_cols", 32))) else r2
    r3 = solve_yagi(P2, nr=nr, init=i3, verbose=verbose, callback=callback, max_iter=max_iter,
                    **{k: v for k, v in s1.items() if k != "max_iter"})
    for r_ in (r1, r2, r3):
        r_["mode"] = mode
    r3["steps"] = {"1D": r1, "rings": r2}
    r3["seconds_pipeline"] = time.time() - tic
    if mode == "estimate":
        r3["estimate_1d"] = dict(W_ore=P1["W_ore"], W_coke=P1["W_coke"], outer=r1.get("outer"))
    return r3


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


def export_raw(res, prefix):
    """Save the raw values of a grid run for re-plotting later: <prefix>.npz (all arrays of the mesh, the columns
    and the stream tubes), <prefix>_cells.csv (one row per cell) and <prefix>_info.json (inputs, results, units)."""
    import json
    g = res["grid"]; rings = res["rings"]; nr, N = np.asarray(g["P"]).shape; Z = np.asarray(g["Z"])
    geo = res["P_used"]["geo"]; R = np.array([m.diameter(z, geo) / 2 for z in Z])
    cellkeys = ["T", "t", "x", "y", "w", "v", "fs", "fl", "fc", "fsi", "rhob", "R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8",
                "rho_N", "u_gas"]
    arr = {f"cell_{k}": np.array([r[k] for r in rings]) for k in cellkeys if k in rings[0]}
    for k, v in g.items():
        if isinstance(v, np.ndarray) or isinstance(v, (list, tuple)) and len(v) and np.ndim(v) > 0:
            try: arr[f"grid_{k}"] = np.asarray(v, dtype=float)
            except Exception: pass
    for k, v in g.get("tubes", {}).items():
        arr[f"tube_{k}"] = np.asarray(v, dtype=float)
    arr["R_wall"] = R; arr["r_mid_m"] = np.outer(np.asarray(g["r_mid"]), R)
    np.savez_compressed(prefix + ".npz", **arr)
    rows = []
    for i in range(nr):
        for j in range(N):
            d = {"column": i + 1, "r/R": float(g["r_mid"][i]), "r (m)": float(g["r_mid"][i] * R[j]), "z (m)": float(Z[j]),
                 "pressure (kgf/m2)": float(g["P"][i][j]), "gas up (Nm3/hr)": float(g["Fn"][i][j]),
                 "gas outward (Nm3/hr)": float(g["Frad"][i][j]) if i < nr - 1 else 0.0,
                 "ore share of cell": float(g["fo"][i][j]), "cohesive (melting) share": float(g["fcz"][i][j]),
                 "softening share": float(np.asarray(g.get("f_soft", np.zeros((nr, N))))[i][j]),
                 "dead zone": int(np.asarray(g["dead"])[i][j]), "solid down (rel.)": float(g["Fs_node"][i][j])}
            for k in cellkeys:
                if k in rings[i]: d[k] = float(rings[i][k][j])
            rows.append(d)
    pd.DataFrame(rows).to_csv(prefix + "_cells.csv", index=False)
    P = res["P_used"]
    keep = {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in P.items()
            if isinstance(v, (int, float, str, bool, np.floating)) and not k.startswith("_")}
    info = dict(kpis=[list(x) for x in bf2d.kpis(res)], hearth={k: float(v) for k, v in (res.get("hearth") or {}).items()
                if isinstance(v, (int, float, np.floating))}, inputs=keep, geometry={k: float(v) for k, v in geo.items()
                if isinstance(v, (int, float, np.floating))}, nr=nr, N=N,
                units=dict(T="K", t="K", x="CO mole fraction", y="CO2", w="H2", v="H2O", fs="ore reduction (0-1)",
                           R1_R8="kmol per m3 bed per hr", pressure="kgf/m2 absolute", gas="Nm3/hr", z="m below stock line"),
                history=res["history"].to_dict(orient="list") if hasattr(res.get("history"), "to_dict") else None)
    json.dump(info, open(prefix + "_info.json", "w"), indent=1, default=float)
    return [prefix + ".npz", prefix + "_cells.csv", prefix + "_info.json"]
