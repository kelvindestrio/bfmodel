# Changelog

Every improvement gets a new version number (APP_VERSION in bfcase.py). When it reaches GitHub, the build makes
a new release with its own BlastFurnaceModel.exe, and the older versions stay downloadable under Releases.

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
