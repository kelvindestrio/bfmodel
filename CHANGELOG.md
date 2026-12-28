# Changelog

Every improvement gets a new version number (APP_VERSION in bfcase.py). When it reaches GitHub, the build makes
a new release with its own BlastFurnaceModel.exe, and the older versions stay downloadable under Releases.

## 9.2 (2026-12-28) — gas direction back to the angle map
- Mesh sheet, last plot: back to the colour map of the gas angle from vertical (as in 9.0); the arrows of 9.1 are removed.

## 9.1 (2026-12-28) — gas direction arrows
- Mesh sheet, last plot: the gas direction is now shown as short arrows over the whole furnace that lean with the gas,
  coloured by how much they lean (red: toward the wall, blue: toward the centre, dark grey: straight up). It replaces the
  angle colour map and shows the zig-zag through the layers, the turn in the cohesive zone and the flow around the dead zone.

## 9.0 (2026-12-28) — the Yagi grid solved in three steps: 1-D → rings → mesh
- **Model "2-D grid, Yagi 1982" now runs three steps**, each one the start of the next:
  1. 1-D shaft + hearth (in Estimate mode it also finds the ore and coke rates);
  2. 2-D rings (8 by default, input "Rings of step 2"): the radial shape;
  3. 2-D Yagi grid, started from the ring profiles (mapped onto the columns): the final result.
  The final answer is that of step 3; the first two only give it a good start. The 1-D and ring results of the same run
  are kept and appear in the run list too, so the three models can be compared with exactly the same inputs
  (Compare tab, Balances tab).
- New defaults for the grid: 32 columns × 301 rows (input "Grid rows"), layers 2 charges thick.
- A previous v9 run is a warm start for all three steps.
- The progress page shows which step is running.

## 8.5 (2026-12-28) — thicker cohesive zone, Yagi layer voidages, finer mesh
- **Cohesive zone from softening to melting** (Yagi grid): the ore layers now start to close at the softening
  temperature (1373 K) and their voidage falls smoothly to 0.10 when melting starts, so the cohesive zone is a thick
  inverted V (4–6 m) instead of a thin melting band. The softening is under-relaxed so the run stays stable.
- **Layer voidages of Yagi (1982), Table 2** for the gas flow: ore 0.36, coke 0.45 (inputs). The reactions keep the
  mixed-bed voidage of the 1-D model.
- **Layer thickness** input (× one charge) for thicker ore / coke layers, and a finer mesh works (e.g. 32 columns ×
  301 rows).
- `bfyagi.export_raw()` saves all raw values of a grid run (npz, one CSV row per cell, JSON with inputs and results)
  for re-plotting.

## 8.4 (2026-12-28) — hearth in the 2-D plots
- Every 2-D map (temperatures, reduction, cohesive-zone zoom, the Yagi gas flow sheet and the mesh sheet) now shows the
  whole furnace: the hearth is drawn to scale below the tuyeres, with the coke bed, the slag and the hot metal of the
  hearth pool and the tuyeres. On temperature maps the hearth uses the same colour scale: hot metal and slag at their
  temperatures from the hearth model (well-mixed pool), the coke bed at the temperature of the dripping liquid.
  Works for the 2-D ring and the 2-D grid models.

## 8.3 (2026-12-28) — Yagi grid closer to Yagi (1982): layers, solid flow, mesh plots
- **Ore and coke layers in every cell** of the shaft, not only in the melting band. Each charge lays a coke layer and
  then an ore layer with the burden surface shape of the charging model; the layers move down with the solids, so
  they bend around the dead zone. Every cell gets its own resistance from Ergun's equation (vector form, |G|):
  inside a cell ore and coke are in series upward and side by side sideways. This gives the zig-zag gas flow through
  the layers that Yagi found.
- **Solids as potential flow** (Yagi Eqs. 19–20) with a **dead zone** (deadman) of coke at the bottom centre
  (radius and height are inputs). The solids are followed along their stream tubes (heating, reduction, melting) and
  mapped back onto the mesh cells; gas sources and gas→solid heat transfer go to the cells the tubes cross. The wall
  heat loss is taken from the wall cells only.
- **Plots drawn on the mesh**, cell by cell (no smoothing between "rings"), with the mesh lines on top. New sheet
  "Mesh, layers and solid flow (Yagi grid)": the mesh with ore / coke / cohesive / dead-zone cells, the solid stream
  tubes, the gas stream lines through the layers, and a close-up of the gas velocity in each cell.
- Still different from Yagi: regular grid (finite volumes) instead of triangles that follow the layers, and our model
  has the Muchi / Yagi–Muchi reactions, which Yagi's 1982 model did not have.

## 8.2 (2026-12-28) — one plot at a time
- Every result sheet with several plots now has a **"Plot" drop-down** above it, with ◀ / ▶ buttons: the plots are
  shown one by one, enlarged (with their colour bar), so you read one plot at a time. The last entry,
  "All plots together", shows the whole sheet as before.
- Works on every result tab: Overview, Inside the furnace (all its sheets), 2-D (both sheets: temperatures and the Yagi
  gas flow), Design check, Compare. "All profiles in one" stays a single sheet. "Save this plot as PNG" saves the plot
  that is shown.

## 8.1 (2026-12-28) — 2-D grid model after Yagi, Takeda & Omori (1982)
- **New model choice in the top bar: "2-D grid, Yagi 1982"** next to "1-D" and "2-D rings". The kinetics
  (1967 / 1970a / 1970b) are chosen as before and work in all three.
- The grid model is **not a ring model**: the shaft is one r–z grid of equal-width columns (16 by default) × 201
  heights, like Yagi's grid.
  - Pressure: Ergun's equation in r and z, linearised and repeated as Yagi did, with continuity and the gas made by
    the reactions; top at P0, one common pressure at the tuyere level.
  - Gas temperature and CO / CO₂ / H₂: finite volumes on the whole grid with upwind fluxes along the 2-D flow field;
    reaction sources from the Muchi / Yagi–Muchi rates, gas→solid heat transfer, wall loss. Gas can go up, sideways
    and down; it is not kept inside a column.
  - Solids move straight down in each column (as in Muchi's and Yagi's models) and are marched with the 1-D solid
    equations. Gas and solids are solved in turn until the gas temperature field stops drifting.
  - Cohesive zone as ore/coke layers (Yagi Table 2): softened ore layers with voidage 0.10, open coke layers; up in
    series, sideways in parallel. Melting front and reaction sources are smoothed cell by cell so the solution does
    not flip-flop.
- **New plot (2-D tab → "Gas flow and pressure (Yagi grid)")**: pressure field with isobars, gas stream lines over the
  gas temperature, gas velocity with flow direction, CO utilisation map; gas flux along the radius at four heights,
  pressure along the height, sideways flow along the height, gas per column entering vs leaving.
- Excel export has a sheet with the grid gas flow field.
- Removed the v8 option "Yagi gas flow on rings" (it was Yagi's equations on the ring grid, not his method). Old case
  files that used it open with the new grid model. The 2-D ring model (v7 gas split) is unchanged.

## 8.0 (2026-12-28) — 2-D gas flow of Yagi (1982)
- **New 2-D gas flow option** (Expert view → Burden → Gas flow, or Quick setup when 2-D is chosen):
  "2-D gas flow, also sideways (Yagi 1982)". The pressure is solved over the whole furnace with Ergun's equation in
  r and z, linearised and repeated until the flow stops changing, together with continuity — the method of Yagi,
  Takeda & Omori, Trans. ISIJ 22 (1982) 884, Eqs. 1–5 — by finite volumes on the ring × height grid. Gas made by
  the reactions (R2, R3, R4, R6, R8) is the source; the top is at P0; all gas enters at the tuyere level.
- Gas can now cross from ring to ring. Each ring still uses the full Muchi/Yagi–Muchi chemistry and heat transfer;
  the gas coming in from a neighbour ring mixes in (temperature and composition), and the ring's gas flow follows
  the 2-D field. The ring model and the 2-D field are solved in turn (under-relaxed) until both settle.
- **Cohesive layers** as in Yagi's Table 2: in the melting band the softened ore layers have voidage 0.10
  (input), the coke layers stay open; going up the layers are in series, going sideways in parallel, so gas
  leaves through the coke "windows". Below the melting zone and just above the tuyeres (0.3 m, raceway): coke only.
- 2-D plot: white arrows show the gas flow for Yagi runs. Results show how much gas crosses between rings.
- The v7 method (same pressure drop in every ring, gas straight up) stays the default and is unchanged.

## 7.0 (2026-12-27) — final version
The final, simple version of the program. The model and its results are the same as 6.2 (B.F. A: 145.9 t/hr,
hot metal 1722 K, 0.57 % Si).

- **Simple view (new default).** One Setup page, "Quick setup": pick B.F. (A) or (D), change the charge (ore, coke,
  oil, coal) and the blast (volume, temperature, humidity, O₂), choose 1-D or 2-D and the mode, press Run. The result
  shows seven key numbers, the main profiles, a one-line design check, and only four tabs (Overview, Inside the
  furnace, 2-D, Design check) with the three most useful plots.
- **Expert view** (check box, top right; remembered): every tab of 6.2 — shape, burden, charging, tuyeres and PCI,
  model and solver, balances, hearth and Rist, compare.
- **Two optional heat settings** (Expert view → Advanced → Model settings, both 0 % = paper by default):
  "Ore-reduction heat given to the gas" and "Wall heat loss taken from the burden". In the paper all reaction heat
  goes to the solid and the wall cools only the gas, so in the thermal reserve zone (4–7 m in B.F. A) the solid is up
  to 7 K hotter than the gas. With 100 % / 50 % this drops to about 3 K; the other results change by < 2 K.

## 6.2 (2026-12-27)
- **Smooth wall heat loss in 2-D.** The wall loss per m² now fades exponentially with the distance from the wall
  (decay length = "Wall heat loss fades over", 1 m at the belly), instead of being spread evenly over a 1 m layer.
  This removes the artificial jump at r/R ≈ 0.8 in the top gas temperature, CO utilisation and cohesive zone, and
  stays independent of the number of rings. The old rule is kept as wall_loss_shape = "layer".

## 6.1 (2026-12-27)
- **Cleaner 2-D plot**: isotherms in cyan (visible on dark and bright colours) and labelled only every 200 K (zoom:
  100 K); lines of equal ore reduction white with a dark edge; cohesive zone as a green outline instead of hatching;
  the zoom fills its panel; one legend under the title instead of a long text line; the gas share panel replaced by
  "ore reduction at the tuyeres" (the gas share is still in the ring table).

## 6.0 (2026-12-27)
For checking a new furnace design. B.F. (A) and B.F. (D) stay as presets; with no PCI, no burden mix and the
assumed-profile 2-D option the results are the same as 5.0.

- **Tuyeres & raceway** (Setup → Tuyeres & PCI): number and diameter of the tuyeres → tuyere velocity, kinetic
  energy, raceway depth (D_R = 0.409 pf^0.693 d_t, ISIJ Int. 62 (2022) No. 3), bosh gas volume and index, flame
  temperature. B.F. (A)/(D) tuyeres are not in the papers: 24 × 170 mm assumed (about 230 m/s).
- **Pulverised coal injection**: coal rate and analysis. Coal C replaces coke C at the tuyeres, coal O and moisture
  burn or gasify extra coke C, coal H and N go to the gas, the ash to the slag. The flame temperature drop is
  worked out from a heat balance with standard data (decomposition heat 1000 kJ/kg assumed). Enters all balances.
- **Burden mix** (Setup → Charging & mix): sinter / pellets / lump ore with their own analysis, share and size; the
  model uses the share-weighted analysis and size (typical analyses offered for new materials).
- **Charging model** (bfcharge.py): bell-less chute (angle program) or bell → trajectory, heaps with the angle of
  repose, several charges until steady → ore and coke layer thickness across the radius. 2-D can use it
  ("From the charging program") instead of an assumed ore/coke profile. Live preview in Setup.
- **Design check** result tab: working volume, productivity, coke/coal/oil rates, tuyere velocity, kinetic energy,
  raceway depth (≤ 1.3 m), RAFT (≥ 2050 °C modern window), bosh gas index, top gas temperature (≥ 110 °C), highest
  gas velocity (2–5 m/s), gas pressure drop vs burden weight, hot metal. Traffic lights; hover a row for the source.
- Not included yet: flooding of the dripping zone, refractory/cooling design, hearth drainage.

## 5.0 (2026-12-27)
Same furnace dimensions and inputs as the papers (B.F. A and D), so all results can be compared with the paper and
with version 4.x.

- **One consistent heat balance ("coupled", new default).** The hearth pool still sets the hot metal temperature,
  but what it takes or gives now changes the bosh gas: the heat the dripping liquid picks up near the raceway is taken
  from the raceway gas, and the hearth CO enters at the hot metal temperature. In 4.6–4.7 both came for free, so heat
  was counted twice (with chemistry 1970b the plant charge gave a 1807 K hearth with 2.6 % Si). Estimate mode with
  the coupled method finds the ore rate so that the hot metal leaves at the target temperature (default 1723 K) and
  the coke from the carbon balance. The v4 methods (paper, Rist) stay selectable under Advanced.
- **Hearth calibration.** Button "Calibrate the hearth to the plant data" (Advanced → Model & solver): runs the case
  and sets the three hearth constants so that the hot metal temperature, Si and Mn match the case's pig iron data.
  Done for B.F. (A), 1970b: η_Si 1.3938×10¹⁶, η_Mn 4.3659×10⁷, φ 1.783. The pool is now heated like a well-mixed
  exchanger, Q = φ·cp·(T_raceway − T_hot metal), so a hotter liquid or less FeO always gives a hotter hearth.
- **Balances.** New "Model checks" table next to the whole-furnace balance: the shaft's own energy and carbon check,
  coke used vs coke charged (surplus or shortage), heat taken from the raceway gas, hearth CO, Rist diagnostic.
  (Fixed: in 4.x the balance table on that tab was overwritten by the old check table.)
- **Solution-loss kinetics option** (left panel): "Paper" or "Later onset" (same rate at 1500 K, activation energy
  90 kcal/mol, so the reaction starts near 1150–1200 K). An assumption for comparison, not from the papers.
- **Compare tab** shows the plant / paper values next to the runs, plus hot metal, slag, heat method and kinetics.
- **Faster solver** (same results): the pressure sweep no longer evaluates the reaction rates, the gas sweep skips the
  solid specific heat, faster interpolation and a table for the 1970a specific heats. B.F. (A), 1970b, Analyse:
  68 s → 46 s (−32 %). 1-D Analyse with the coupled hearth about 1.5 min, Estimate about 2–3 min.
- **Simpler window.** Model, mode, chemistry and kinetics moved to the left panel; Setup has 5 tabs (Overview,
  Furnace, Burden, Tuyeres, Advanced); Result has 6 tabs (Overview with the key numbers as cards, Inside the furnace
  with one plot and a drop-down, 2-D, Balances, Hearth & Rist, Compare). Default chemistry of the presets: 1970b.
- GitHub build: the optional PyQt5 check now stops after 15 minutes instead of using up the job time.

## 4.7 (2026-12-23)
- Choice of heat balance method (Model & Solver tab):
  * Paper (Muchi / Yagi): hot metal temperature from the hearth pool energy balance (as before);
  * Rist: hot metal temperature closes the Rist heat balance of the lower zone (below T_R, point P of the Rist
    diagram). In Estimate mode the ore rate is found so that this balance closes at a target hot metal temperature
    and the coke from the carbon balance.
  New inputs: T_R, share of the wall loss below T_R, target hot metal temperature.
- New result tab "Rist Diagram": operating line of the run with the points A, E, W, P, D, the ideal line and the
  Rist heat balance of the lower zone.
- Hearth: silicon reduced in the shaft (R8) above what the hot metal keeps is re-oxidised in the hearth (it takes
  oxygen back from the gas), so the oxygen and carbon balances close better.

## 4.6 (2026-12-23)
- Physics fix: the CO made in the hearth (last FeO, Si and Mn reduced by coke) now rises with the bosh gas into the
  shaft, and its carbon is part of the carbon the coke must supply (Estimate mode).
- 2-D Estimate: the charge is found with the 1-D model + hearth, then the rings are solved with that charge.
- Mass & Energy Balance tab redrawn as Sankey diagrams (band width = stream size, "not closed" shown in grey,
  closure badge green < 1 %, yellow < 5 %); small energy items are grouped as "others".

## 4.5 (2026-12-23)
- New result tab "Mass & Energy Balance": block diagrams of the carbon, iron, oxygen and energy balance of the whole
  furnace (inputs in green on the left, outputs in red on the right, arrow width = share), with the closure, and a
  table of every stream. Works for 1-D and 2-D runs; also written to the Excel export.

## 4.4 (2026-12-23)
- 2-D fix: the wall heat loss is now shared by the rings within a fixed wall layer (new input, default 1 m), not
  put into the outermost ring only. Before, the result near the wall depended on the number of rings (with 16
  rings the wall ring's top gas fell to 321 K). Now 4 and 16 rings agree within about 10 K and 0.3 m at the same
  radius; the wall top gas is about 450 K.

## 4.3 (2026-12-23)
- 2-D Rings tab: isotherms (every 100 K) on the gas and solid temperature maps, lines of equal ore reduction on
  the f_s map, and isotherms every 50 K in the cohesive zone zoom. Maps now in one row, radial plots below.
- Tested with 16 rings × 401 height points (about 7 minutes on 2 cores).

## 4.2 (2026-12-23)
- Finer 2-D: default 8 rings (up to 16); maps are interpolated smoothly between the rings.
- Cohesive zone drawn as a zone, not a line: from the softening temperature (new input, default 1373 K) down to
  the end of melting, on the maps and in a new zoom panel with solid-temperature isotherms.
- New panel "cohesive zone boundaries" (softening, melting start, melting end along the radius); the ring table
  and the 2-D summary list the cohesive zone top and the end of melting.

## 4.1 (2026-12-23)
- Fixed: the 2-D model could not be started from the Run button.
- 2-D is faster: the whole furnace is solved once as a 1-D first guess, then every ring starts from it.
- Plots are never squeezed any more (no text on top of each other); every plot can be scrolled.
- Furnace tab: the hearth inputs sit under the dimensions, so the shape preview keeps its size.
  Burden tab: dust and the 2-D burden distribution are in a side panel next to the materials.
- Progress page redraws once per second (smoother).
- Temperatures tab: new panel "gas − solid temperature" (T − t) along the height, so the gap is easy to read.
- The self-test now runs the Run-button path for 1-D and 2-D.

## 4.0 (2026-12-23)
- Model choice 1-D or 2-D. 2-D = ring model: equal-area rings from the centre to the wall, each a full column;
  ore/coke ratio profile along the radius; the blast is shared so all rings have the same pressure drop;
  wall heat loss only in the wall ring; results: r-z maps, cohesive zone shape, top gas along the radius.
- Hearth model: one mixed liquid pool. Hot metal and slag temperature and the hot metal C, Si, Mn are results.
- Top dust is calculated (dust ratio x charge) instead of being an input.
- Furnace and streams drawing (to scale, inputs left, outputs right) in Setup and Result.
- New Setup order: Furnace & Streams, Furnace (with hearth), Burden (with dust and radial distribution),
  Tuyeres & Raceway, Parameter, Model & Solver.
- Fixed: the window crashed at start (a missing function in 3.x).
- One-file BlastFurnaceModel.exe (no installation).

## 3.3 and earlier
- 1-D model of Muchi (1967) and Yagi & Muchi (1970a, 1970b), Analyse and Estimate modes, burden composition plot
  with measured-data check, offline running.
