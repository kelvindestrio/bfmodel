# Blast Furnace Model 9.1 (desktop program)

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

**Simple view (default in 7.0).** Setup is one page, **Quick setup**: pick **B.F. (A)** or **B.F. (D)**, change the
charge (ore, coke, oil, coal) and the blast if you like, choose **1-D / 2-D** and **Analyse / Estimate** on the
left, press **Run**. The result shows the key numbers, the main profiles and a one-line design check, in four tabs.
Tick **Expert view** (top right) to see every input and result described below.

**Left panel**: Setup · Progress · Result, then the main choices and the **Run** button (Chemistry and Solution
loss only in the Expert view).

| Choice | Options |
|---|---|
| **Model** | **1-D** (one column) or **2-D** (rings from centre to wall) |
| **Mode** | **Analyse** (charge given → what happens inside) or **Estimate** (ore and coke found) |
| **Chemistry** | **1967**, **1970a** (+ water gas shift rate, silica reduction), **1970b** (+ gas pressure in the rates; default) |
| **Solution loss** | **Paper** or **Later onset** (v5 option, starts near 1150–1200 K) |

**Setup tabs**: **Overview** (furnace and streams drawn to scale), **Furnace** (dimensions + hearth), **Burden**
(materials, analyses, dust ratio, burden distribution for 2-D), **Charging & mix** (burden mix of sinter / pellets /
lump ore, charging device and program with a preview), **Tuyeres & PCI** (blast, O₂, top pressure, number and size
of tuyeres, pulverised coal), **Advanced** (bed and particle data, model switches, heat balance method, hearth
calibration, solver).

**Checking a new furnace (v6)**: start from B.F. (A) or (D), change the dimensions in Furnace, the burden and
charging in Charging & mix, the blast, tuyeres and coal in Tuyeres & PCI. Run (Estimate finds the ore and coke for
the target hot metal temperature) and open **Design check**. The further the design is from B.F. (A), the more the
results are an extrapolation: if you have plant data of a similar furnace, run it in Analyse and recalibrate the
hearth first (Advanced).

**Result tabs**: **Overview** (key numbers as cards, main profiles, all numbers), **Inside the furnace** (choose a plot:
temperatures, furnace and streams, flow and pressure, reactions, burden, maps), **2-D** (only for 2-D runs),
**Balances** (C, Fe, O, energy Sankey diagrams, table and model checks), **Hearth & Rist**, **Design check**
(traffic-light checks with sources), **Compare** (runs side by side with the plant / paper values). **Export ▾** saves a plot or everything to Excel.

**Model (top bar)**: "1-D (height)", "2-D rings" (each ring a 1-D column, blast shared for the same pressure drop) or
"2-D grid, Yagi 1982" (v9: solved in three steps, 1-D → 8 rings → mesh; one r–z grid of equal-width columns; pressure and gas solved on the whole grid with
Ergun's equation after Yagi, Takeda & Omori, Trans. ISIJ 22 (1982) 884; ore and coke layers in every cell; solids as
potential flow around a dead zone; plots drawn on the mesh). The kinetics model (1967 / 1970a / 1970b) is chosen separately and works with all three.

**Heat balance methods** (Advanced): **Coupled (v5, default)**, Paper (v4), Rist (v4). Coupled = hearth pool energy
balance, with the heat the liquid takes near the raceway removed from the bosh gas and the hearth CO entering at the
hot metal temperature, so nothing is counted twice.

Run time (B.F. A, 1970b): 1-D Analyse with hearth about 1.5 minutes; Estimate about 2–3 minutes; 2-D with 4 rings about
8–10 minutes.

---

## 3. What the new parts calculate

**Hearth** (`bfhearth.py`). One well-mixed pool of iron and slag below the tuyeres. It reduces the last FeO, moves Si
and Mn from slag to metal, dissolves carbon up to saturation, and closes the heat balance → hot metal and slag
temperature and composition. These go back into the overall balance (outer loop until they stop changing).
Three constants (how far Si and Mn get towards equilibrium, how much raceway heat the liquid picks up) are set on
B.F. (A) with chemistry 1970b by the calibration button, so that case gives about 1723 K, 0.58 % Si, 0.76 % Mn. They
are then fixed; other inputs are predicted. In v5 the raceway heat the liquid takes is removed from the bosh gas.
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
