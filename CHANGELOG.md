# Changelog

Every improvement gets a new version number (APP_VERSION in bfcase.py). When it reaches GitHub, the build makes
a new release with its own BlastFurnaceModel.exe, and the older versions stay downloadable under Releases.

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
