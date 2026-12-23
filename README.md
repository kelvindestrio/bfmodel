# Blast Furnace Model 4.7 (desktop program)

A Windows program for the blast furnace model of **Muchi (1967)** and **Yagi & Muchi (1970)**, now with:

* a **1-D or 2-D** choice (2-D = rings from the centre to the wall),
* a **hearth model** (hot metal temperature and C, Si, Mn are results, not inputs),
* **calculated top dust** (every output comes from the model),
* a **furnace and streams drawing** (to scale, inputs left, outputs right).

---

## 1. Get a program that runs without installing anything

The result is **one file, `BlastFurnaceModel.exe`**. Copy it anywhere (USB stick, another PC) and double-click it.
Nothing needs to be installed on the PC that runs it. You make this file **once**, in one of two ways.

### Easiest: download a finished version

Open <https://github.com/kelvindestrio/bfmodel/releases>, click the newest **BlastFurnaceModel_vX.Y.exe**, and run it.
Every improvement gets a new version there; older versions stay.

### Way A: on your own PC (needs Python and internet once)

1. Install Python 3.12 from <https://www.python.org/downloads/> and tick **"Add python.exe to PATH"** (only on this PC).
2. Unzip this folder, for example to `C:\BlastFurnaceModel`.
3. Double-click **`build_exe.bat`**. It downloads the libraries, tests the app, and builds the file (10–20 minutes).
4. The program is **`dist\BlastFurnaceModel.exe`**. That one file is all you need from now on.

### Way B: GitHub builds it for you (no Python on your PC)

1. Make a free account at <https://github.com>, then **+ → New repository** (any name) → **Create repository**.
2. Click **uploading an existing file**, drag in **everything** inside this folder (including the `.github` folder),
   click **Commit changes**. (If `.github` is missing: **Add file → Create new file**, name
   `.github/workflows/build-windows.yml`, paste the content of that file, **Commit changes**.)
3. Open the **Actions** tab and wait for the green tick (about 15 minutes). The build also checks the model and
   runs the app's self-test.
4. Click the run → under **Artifacts** click **BlastFurnaceModel-windows** → unzip → **`BlastFurnaceModel.exe`**.

Windows may say *"Windows protected your PC"* the first time (the program is not signed). Click **More info → Run anyway**.
The first start takes 10–20 s because the file unpacks itself.

### Without building: run with Python

Double-click **`run_app.bat`**. It uses Anaconda or an existing Python if it already has the libraries (no internet),
or the `wheels` folder made by `make_offline_pack.bat`, or downloads the libraries once.

---

## 2. Using the program

**Top bar**

| Choice | Options |
|---|---|
| **Model** | **1-D** (one column, values change with height) or **2-D** (rings from centre to wall) |
| **Mode** | **Analyse** (charge given → what happens inside) or **Estimate** (charge found; in 2-D the charge comes from the 1-D search) |
| **Chemistry** | **1967**, **1970a** (+ water gas shift rate, silica reduction), **1970b** (+ gas pressure in the rates) |

**Setup tabs** (in this order)

* **Furnace & Streams**: the furnace drawn to scale with all streams. Inputs S1–S7 on the left, outputs S8–S11 on the
  right (filled in after a run).
* **1 · Furnace**: heights and diameters + **hearth** (depth, liquid level, hearth heat loss; on/off).
* **2 · Burden**: charge materials and their analysis, **top dust ratio** (kg dust per t charge; the dust rate is
  calculated from it) and the **burden distribution along the radius** for 2-D (number of rings, ore/coke profile:
  uniform, more coke in the centre, more coke at the wall, and its strength).
* **3 · Tuyeres & Raceway**: blast rate, temperature, humidity, O₂ enrichment, oil temperature, top pressure.
* **4 · Parameter** and **5 · Model & Solver**: bed and particle data, physics switches, solver settings, and the
  **heat balance method**: Paper (hearth pool) or Rist (lower-zone heat balance of the Rist diagram).

**Run** → **Progress** (live temperature profile, convergence, log) → **Result**.

**Result tabs**: Summary, Temperatures & Gas, Flow & Pressure, Reactions, Burden, All-in-One, Furnace Maps,
**2-D Rings** (r–z maps, cohesive zone shape, top gas along the radius, gas share per ring), **Furnace & Streams**,
Balance Check, **Hearth & Rings** (tables), **Mass & Energy Balance** (C, Fe, O and energy diagrams + table), Compare. **Export to Excel** also writes the hearth and the rings.

Run time (B.F. A): 1-D with hearth about 1–2 minutes; 2-D with 4 rings about 8–10 minutes (each ring is a full column
and the blast split is repeated until all rings have the same pressure drop, usually 3 times).

---

## 3. What the new parts calculate

**Hearth** (`bfhearth.py`). One well-mixed pool of iron and slag below the tuyeres. It reduces the last FeO, moves Si
and Mn from slag to metal, dissolves carbon up to saturation, and closes the heat balance → hot metal and slag
temperature and composition. These go back into the overall balance (outer loop until they stop changing).
Two constants (how far Si and Mn get towards equilibrium, how much raceway heat the liquid picks up) were set once on
B.F. (A) with chemistry 1970b, so that case gives 1723 K, 0.58 % Si, 0.76 % Mn. They are fixed; other inputs are
predicted. Example: hearth heat loss 2 → 4 × 10⁶ kcal/hr gives 1723 → 1707 K and Si 0.58 → 0.41 %.
Carbon is taken at saturation (4.87 % for B.F. A; measured 4.59 %).

**2-D ring model** (`bf2d.py`). The furnace is cut into equal-area rings. Each ring is solved with the full 1-D model.
The ore/coke ratio of each ring follows the chosen profile; the blast is shared so that every ring has the same
pressure drop (coke-rich rings take more gas); the wall heat loss is taken by the rings within 1 m of the wall; all liquids meet in one
hearth. Example, B.F. A, 1970b, 4 rings, more coke in the centre (20 %): top gas 645 / 608 / 575 / 414 K from centre to
wall, melting starts at 23.6 / 24.3 / 24.6 / 24.8 m (an inverted V), hot metal 1705 K.
Simplification: no sideways gas flow inside the bed, and the solids move straight down.

**Top dust** (`bfmodel.add_derived`). Dust = dust ratio × charge. 13.4 kg/t reproduces the 4.2 t/hr of B.F. (A);
the dust rate follows when the charge changes.

---

## 4. Files

| File | What it does |
|---|---|
| `app.py` | the window (PySide6 or PyQt5), `--selftest` |
| `bfmodel.py` | the shaft model: three chemistries × two modes |
| `bfhearth.py` | the hearth pool |
| `bf2d.py` | the 2-D ring model |
| `bfcase.py` | inputs of one case, material library, checks, save/open, Excel export |
| `bfplots.py` | all plots, the furnace and streams drawing, light and dark theme |
| `build_exe.bat` | builds the one-file `BlastFurnaceModel.exe` on your PC |
| `.github/workflows/build-windows.yml` | the same build on GitHub |
| `run_app.bat`, `make_offline_pack.bat` | run with Python, or prepare an offline install |
| `BF_Model_Muchi_Yagi.ipynb` | the notebook of the 1-D model |
