"""Blast Furnace Model - desktop app (Setup → Progress → Result).

Model: Muchi (1967) / Yagi & Muchi (1970) shaft model (1-D, or 2-D ring columns) + hearth pool + calculated dust.
Run:   python app.py
"""
import sys, os, copy, time, math, traceback
from datetime import datetime

if sys.stdout is None: sys.stdout = open(os.devnull, "w")      # a windowed .exe has no console
if sys.stderr is None: sys.stderr = open(os.devnull, "w")

# ---- Qt: PySide6 (normal), or PyQt5 (comes with Anaconda), so the program also runs offline with an existing Python
_WIDGETS = ("QApplication QMainWindow QWidget QFrame QLabel QPushButton QToolButton QMenu QLineEdit QComboBox QCheckBox "
            "QDoubleSpinBox QSpinBox QTabWidget QStackedWidget QVBoxLayout QHBoxLayout QGridLayout QFormLayout QGroupBox "
            "QScrollArea QTableWidget QTableWidgetItem QHeaderView QAbstractItemView QProgressBar QPlainTextEdit QTextBrowser "
            "QListWidget QListWidgetItem QFileDialog QMessageBox QInputDialog QDialog QDialogButtonBox QSplitter QSizePolicy "
            "QButtonGroup QStatusBar").split()
try:
    from PySide6 import QtCore, QtGui, QtWidgets
    Signal = QtCore.Signal; QT_BINDING = "PySide6"
except ImportError:
    from PyQt5 import QtCore, QtGui, QtWidgets
    Signal = QtCore.pyqtSignal; QT_BINDING = "PyQt5"
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.AA_EnableHighDpiScaling, True)
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.AA_UseHighDpiPixmaps, True)
os.environ["QT_API"] = QT_BINDING.lower()
Qt, QObject, QThread, QSettings = QtCore.Qt, QtCore.QObject, QtCore.QThread, QtCore.QSettings
QFont, QColor, QBrush, QPalette = QtGui.QFont, QtGui.QColor, QtGui.QBrush, QtGui.QPalette
globals().update({n: getattr(QtWidgets, n) for n in _WIDGETS})

import matplotlib
matplotlib.use("QtAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavToolbar

import numpy as np
import bfmodel as m
import bfcase as bc
import bfplots as bp
import bfhearth as bh
import bf2d
import bfyagi
import bfbalance

APP_NAME = "Blast Furnace Model"

LIGHT = dict(bg="#FFFFFF", bg1="#F6F7F8", line="#E3E5E8", text="#1B1F27", text2="#6B7280", accent="#2563EB", onaccent="#FFFFFF",
             hover="#EEF0F2", field="#FFFFFF", warn="#B45309", danger="#B42318", ok="#15803D", sel="#E8EEFC")
DARK = dict(bg="#1E1F22", bg1="#18191B", line="#33353A", text="#E6E7E9", text2="#9AA0A8", accent="#5B8DEF", onaccent="#0F1115",
            hover="#2A2C30", field="#26282C", warn="#F0A24B", danger="#F87171", ok="#4ADE80", sel="#25324D")


def make_style(p):
    """One flat style sheet for the whole window, from a palette (LIGHT or DARK)."""
    return f"""
QWidget {{ color: {p['text']}; }}
QMainWindow, QWidget#page, QStackedWidget, QScrollArea, QScrollArea > QWidget > QWidget, QTabWidget > QWidget {{ background: {p['bg']}; }}
QFrame#topbar {{ background: {p['bg1']}; border-bottom: 1px solid {p['line']}; }}
QFrame#nav {{ background: {p['bg1']}; border-right: 1px solid {p['line']}; }}
QLabel#title {{ font-weight: 600; font-size: 10.5pt; }}
QLabel#hint, QLabel#subtitle, QLabel#kpiTitle {{ color: {p['text2']}; }}
QLabel#kpiValue {{ font-family: Consolas, "DejaVu Sans Mono", monospace; }}
QFrame#kpicard {{ background: {p['bg1']}; border: 1px solid {p['line']}; border-radius: 6px; }}
QLabel#kpiBig {{ font-size: 15pt; font-weight: 600; }}
QLabel#navhead {{ color: {p['text2']}; font-size: 8.5pt; padding: 0 2px; }}
QLabel#badge {{ color: {p['warn']}; font-weight: 600; }}
QLabel#ok {{ color: {p['ok']}; }}
QLabel#warn {{ color: {p['warn']}; }}
QPushButton {{ background: transparent; border: 1px solid {p['line']}; border-radius: 4px; padding: 5px 12px; }}
QPushButton:hover {{ background: {p['hover']}; }}
QPushButton:disabled {{ color: {p['text2']}; }}
QPushButton#navbtn {{ text-align: left; border: none; border-left: 2px solid transparent; border-radius: 0; padding: 8px 14px; color: {p['text2']}; }}
QPushButton#navbtn:checked {{ color: {p['text']}; font-weight: 600; border-left: 2px solid {p['accent']}; }}
QPushButton#navbtn:hover:!checked {{ background: {p['hover']}; }}
QPushButton#run {{ background: {p['accent']}; color: {p['onaccent']}; border: none; font-weight: 600; padding: 8px; }}
QPushButton#run:hover {{ background: {p['accent']}; }}
QPushButton#run[running="true"] {{ background: {p['danger']}; }}
QToolButton {{ background: transparent; border: 1px solid {p['line']}; border-radius: 4px; padding: 4px 10px; }}
QToolButton:hover {{ background: {p['hover']}; }}
QLineEdit, QDoubleSpinBox, QSpinBox, QComboBox, QPlainTextEdit, QTextBrowser, QListWidget {{ background: {p['field']}; border: 1px solid {p['line']};
    border-radius: 4px; padding: 3px 6px; selection-background-color: {p['sel']}; selection-color: {p['text']}; }}
QComboBox QAbstractItemView {{ background: {p['field']}; border: 1px solid {p['line']}; selection-background-color: {p['sel']}; }}
QDoubleSpinBox:disabled {{ color: {p['text2']}; }}
QGroupBox {{ border: none; border-top: 1px solid {p['line']}; margin-top: 16px; padding-top: 10px; font-weight: 600; }}
QGroupBox::title {{ subcontrol-origin: margin; left: 0px; padding: 0 6px 0 0; color: {p['text']}; }}
QFrame#card {{ border: 1px solid {p['line']}; border-radius: 4px; }}
QTabWidget::pane {{ border: none; border-top: 1px solid {p['line']}; }}
QTabBar::tab {{ background: transparent; color: {p['text2']}; padding: 7px 2px; margin-right: 18px; border: none; border-bottom: 2px solid transparent; }}
QTabBar::tab:selected {{ color: {p['text']}; border-bottom: 2px solid {p['accent']}; }}
QTabBar::tab:hover:!selected {{ color: {p['text']}; }}
QTableWidget {{ background: {p['bg']}; border: 1px solid {p['line']}; gridline-color: {p['line']}; alternate-background-color: {p['bg1']};
    selection-background-color: {p['sel']}; selection-color: {p['text']}; }}
QHeaderView::section {{ background: {p['bg1']}; color: {p['text2']}; border: none; border-bottom: 1px solid {p['line']}; padding: 4px 6px; }}
QProgressBar {{ border: none; background: {p['line']}; border-radius: 2px; max-height: 4px; }}
QProgressBar::chunk {{ background: {p['accent']}; border-radius: 2px; }}
QStatusBar {{ background: {p['bg1']}; border-top: 1px solid {p['line']}; color: {p['text2']}; }}
QScrollBar:vertical {{ background: transparent; width: 10px; }} QScrollBar::handle:vertical {{ background: {p['line']}; border-radius: 4px; min-height: 30px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ height: 0; width: 0; }}
QToolTip {{ background: {p['field']}; color: {p['text']}; border: 1px solid {p['line']}; }}
"""


def make_palette(p):
    pal = QPalette()
    for role, key in [(QPalette.Window, "bg"), (QPalette.WindowText, "text"), (QPalette.Base, "field"), (QPalette.AlternateBase, "bg1"),
                      (QPalette.Text, "text"), (QPalette.Button, "bg1"), (QPalette.ButtonText, "text"), (QPalette.Highlight, "sel"),
                      (QPalette.HighlightedText, "text"), (QPalette.ToolTipBase, "field"), (QPalette.ToolTipText, "text"),
                      (QPalette.PlaceholderText, "text2")]:
        pal.setColor(role, QColor(p[key]))
    for role in (QPalette.Text, QPalette.WindowText, QPalette.ButtonText):
        pal.setColor(QPalette.Disabled, role, QColor(p["text2"]))
    return pal



def setv(spin, v):
    """Set a spin box from any number (QSpinBox needs an int, QDoubleSpinBox a float; PyQt5 is strict about this)."""
    spin.setValue(int(round(float(v))) if isinstance(spin, QSpinBox) else float(v))

def system_is_dark():
    """True when Windows (or the desktop) uses the dark theme."""
    try:
        return QApplication.styleHints().colorScheme() == Qt.ColorScheme.Dark
    except Exception:
        pass
    try:
        import winreg
        k = winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Software\Microsoft\Windows\CurrentVersion\Themes\Personalize")
        return winreg.QueryValueEx(k, "AppsUseLightTheme")[0] == 0
    except Exception:
        return False


# ============================================================================= small helpers
def spin_for(field, on_change):
    """QDoubleSpinBox for one field spec (key, label, unit, scale, decimals, min, max, step, tip)."""
    key, label, unit, scale, dec, lo, hi, step, tip = field
    s = QDoubleSpinBox()
    s.setDecimals(dec); s.setRange(lo, hi); s.setSingleStep(step); s.setKeyboardTracking(False)
    s.setSuffix(f"  {unit}" if unit and unit != "–" else "")
    s.setAlignment(Qt.AlignRight); s.setMinimumWidth(150)
    if tip: s.setToolTip(tip)
    s.field = field
    s.valueChanged.connect(lambda v, k=key, sc=scale: on_change(k, v / sc))
    return s


def set_tab_visible(tabs, i, on):
    """QTabWidget.setTabVisible (Qt ≥ 5.15), with a fallback that only disables the tab."""
    if hasattr(tabs, "setTabVisible"): tabs.setTabVisible(i, on)
    else: tabs.setTabEnabled(i, on)


def section_label(text):
    lab = QLabel(text); f = lab.font(); f.setBold(True); f.setPointSizeF(f.pointSizeF() + 1); lab.setFont(f)
    return lab


def card(widget_or_layout, title=None):
    box = QGroupBox(title) if title else QFrame()
    if not title: box.setObjectName("card")
    lay = QVBoxLayout(box)
    if isinstance(widget_or_layout, QWidget): lay.addWidget(widget_or_layout)
    else: lay.addLayout(widget_or_layout)
    return box


class PlotPanel(QWidget):
    """A matplotlib figure with the zoom / pan / save toolbar."""

    def __init__(self, figsize=(12, 5.5), toolbar=True, min_px_per_inch=88, panels=True):
        super().__init__()
        self.fig = Figure(figsize=figsize, layout=None)
        self.canvas = FigureCanvas(self.fig)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        # never squeeze the figure below its design size (text would overlap); scroll instead
        self.canvas.setMinimumSize(int(figsize[0] * min_px_per_inch), int(figsize[1] * min_px_per_inch))
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0)
        # v8.2: a sheet with several plots is shown one plot at a time (drop-down + previous / next), or all together
        self._fn = self._res = None; self._pick = 0; self._names = []; self.use_panels = panels
        self.prow = QWidget(); pr = QHBoxLayout(self.prow); pr.setContentsMargins(0, 2, 0, 2)
        pr.addWidget(QLabel("Plot"))
        self.pbox = QComboBox(); self.pbox.setMinimumWidth(340); self.pbox.currentIndexChanged.connect(self._picked)
        self.pprev = QToolButton(); self.pprev.setText("◀"); self.pprev.setToolTip("previous plot")
        self.pnext = QToolButton(); self.pnext.setText("▶"); self.pnext.setToolTip("next plot")
        self.pprev.clicked.connect(lambda: self._step(-1)); self.pnext.clicked.connect(lambda: self._step(1))
        self.pcount = QLabel(""); self.pcount.setObjectName("hint")
        for wdg in (self.pbox, self.pprev, self.pnext, self.pcount): pr.addWidget(wdg)
        pr.addStretch(1); lay.addWidget(self.prow); self.prow.setVisible(False)
        if toolbar:
            lay.addWidget(NavToolbar(self.canvas, self))
        sa = QScrollArea(); sa.setWidgetResizable(True); sa.setFrameShape(QFrame.NoFrame); sa.setWidget(self.canvas)
        lay.addWidget(sa)

    def draw(self):
        self.canvas.draw_idle()

    ALL = "All plots together"

    def show(self, fn, res):
        """Draw fn(fig, res); if the sheet has several plots, keep only the chosen one (v8.2)."""
        self._fn, self._res = fn, res; self.render()

    def render(self):
        if self._fn is None: return
        self._fn(self.fig, self._res)
        ps = bp.panels(self.fig) if self.use_panels else []
        names = [f"{i + 1}. {p['name']}" for i, p in enumerate(ps)]
        multi = len(ps) >= 2
        if names != self._names:
            self._names = names
            self.pbox.blockSignals(True); self.pbox.clear()
            if multi: self.pbox.addItems(names + [self.ALL])
            self.pbox.blockSignals(False)
        if multi:
            self._pick = min(self._pick, len(ps))
            self.pbox.blockSignals(True); self.pbox.setCurrentIndex(self._pick); self.pbox.blockSignals(False)
            if self._pick < len(ps):
                bp.isolate(self.fig, self._pick)
                self.pcount.setText(f"plot {self._pick + 1} of {len(ps)}")
            else:
                self.pcount.setText(f"all {len(ps)} plots")
        self.prow.setVisible(multi); self.draw()

    def _picked(self, i):
        if i < 0: return
        self._pick = i; self.render()

    def _step(self, d):
        n = self.pbox.count()
        if n: self.pbox.setCurrentIndex((self.pbox.currentIndex() + d) % n)


def restyle(widget, name):
    """Change the style class (objectName) of a label and apply it at once."""
    widget.setObjectName(name); widget.style().unpolish(widget); widget.style().polish(widget)


def scroll(widget):
    sa = QScrollArea(); sa.setWidgetResizable(True); sa.setFrameShape(QFrame.NoFrame); sa.setWidget(widget)
    return sa


# ============================================================================= solver thread
class SolverWorker(QObject):
    progress = Signal(object)
    finished = Signal(object)
    failed = Signal(str)

    def __init__(self, P, init, solver, mode="analyse", dim="1D"):
        super().__init__()
        self.P, self.init, self.solver, self.mode, self.dim = P, init, solver, mode, dim
        self._stop = False

    def stop(self):
        self._stop = True

    def run(self):
        try:
            hist = []; last = [0.0]

            def cb(it, Z, prof, row):
                if it < 0:                                   # estimate mode: one step of the charge search is done
                    self.progress.emit(dict(outer=dict(row)))
                    return not self._stop
                if it == 0:
                    hist.clear()
                hist.append(dict(row))
                now = time.time()
                if it == 0 or now - last[0] > 1.0:
                    last[0] = now
                    self.progress.emit(dict(it=it, Z=Z.copy(), T=prof["T"].copy(), t=prof["t"].copy(),
                                            hist=list(hist), z_melt=row["z_melt"]))
                return not self._stop

            s = self.solver
            opts = dict(n_grid=int(s["n_grid"]), drift_tol=float(s["drift_tol"]), window=int(s["window"]),
                        max_iter=int(s["max_iter"]), verbose=False, callback=cb)
            if self.dim == "2DY":                                 # v9: 1-D -> 2-D rings -> 2-D Yagi grid
                def cb3(d):
                    if any(k in d for k in ("grid_sweep", "stage", "split", "split_start", "ring_done")):
                        self.progress.emit(dict(d)); return not self._stop
                    if d["it"] == 0:
                        self.progress.emit(dict(ring=d["ring"], n=d["n"], step=d["step"], grid=True))
                    return cb(d["it"], d["Z"], d["prof"], d["row"])
                o3 = dict(n_grid=opts["n_grid"], drift_tol=opts["drift_tol"], window=opts["window"], verbose=False, callback=cb3)
                init = self.init if (self.init is not None and (self.init.get("steps") or self.init.get("dim") != "2D")) else None
                res = bfyagi.solve_v9(self.P, mode=self.mode, init=init, **o3)
                self.finished.emit(res); return
            if self.dim == "2D":
                def cb2(d):
                    if "split" in d or "split_start" in d or "ring_done" in d:
                        self.progress.emit(dict(d)); return not self._stop
                    if d["it"] == 0:
                        self.progress.emit(dict(ring=d["ring"], n=d["n"], step=d["step"]))
                    return cb(d["it"], d["Z"], d["prof"], d["row"])
                o2 = dict(opts); o2["callback"] = cb2
                init = self.init if (self.init is not None and self.init.get("dim") == "2D") else None
                if self.mode == "estimate":
                    res = bf2d.solve_2d_estimate(self.P, **o2)
                else:
                    res = bf2d.solve_2d(self.P, init=init, **o2)
                self.finished.emit(res); return
            init1 = self.init if (self.init is None or self.init.get("dim") != "2D") else None
            if self.P.get("hearth", True):
                if self.mode == "estimate":
                    start = dict(ore_scale=1.0, W_coke=None)
                    if init1 is not None and init1.get("mode") == "estimate":
                        start = dict(ore_scale=init1["P_used"]["W_ore"] / self.P["ref"]["W_ore"], W_coke=init1["P_used"]["W_coke"])
                    opts.update(start)
                res = bh.solve_1d_with_hearth(self.P, mode=self.mode, init=init1, **opts)
                self.finished.emit(res); return
            self.init = init1
            if self.mode == "estimate":
                start = dict(ore_scale=1.0, W_coke=None)
                if self.init is not None and self.init.get("mode") == "estimate":          # start from the last charge found
                    start = dict(ore_scale=self.init["P_used"]["W_ore"] / self.P["ref"]["W_ore"], W_coke=self.init["P_used"]["W_coke"])
                res = m.solve_productivity(self.P, init=self.init, **start, **opts)
            else:
                res = m.solve_furnace(self.P, init=self.init, **opts)
            self.finished.emit(res)
        except Exception:
            self.failed.emit(traceback.format_exc())


# ============================================================================= SETUP tabs
class CalibrationWorker(QObject):
    """Runs bfhearth.calibrate_hearth in a thread (a few minutes)."""
    progress = Signal(str); finished = Signal(object); failed = Signal(str)

    def __init__(self, P, solver):
        super().__init__(); self.P, self.solver = P, solver; self._stop = False

    def stop(self):
        self._stop = True                      # stops after the current calibration step

    def run(self):
        try:
            s = {k: self.solver[k] for k in ("n_grid", "drift_tol", "window", "max_iter")}
            consts, res = bh.calibrate_hearth(self.P, verbose=False,
                                              report=lambda t: (self.progress.emit(t), not self._stop)[1], **s)
            self.finished.emit((consts, res))
        except Exception:
            self.failed.emit(traceback.format_exc())


class FormTab(QWidget):
    """Groups of number fields (Operating Condition, Parameter, ...)."""

    def __init__(self, main, groups, intro=None, columns=2):
        super().__init__()
        self.main = main; self.spins = []
        inner = QWidget(); grid = QGridLayout(inner); grid.setHorizontalSpacing(14); grid.setVerticalSpacing(6)
        row = 0
        if intro:
            lab = QLabel(intro); lab.setWordWrap(True); lab.setObjectName("hint"); grid.addWidget(lab, 0, 0, 1, columns); row = 1
        for i, (title, fields) in enumerate(groups.items()):
            box = QGroupBox(title); form = QFormLayout(box); form.setLabelAlignment(Qt.AlignLeft)
            for f in fields:
                s = spin_for(f, self.changed); self.spins.append(s)
                lab = QLabel(f[1]); lab.setToolTip(f[8]); form.addRow(lab, s)
            grid.addWidget(box, row + i // columns, i % columns, Qt.AlignTop)
        grid.setRowStretch(row + len(groups), 1)
        self.extra = QVBoxLayout(); grid.addLayout(self.extra, row + len(groups) + 1, 0, 1, columns)
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.addWidget(scroll(inner))

    def changed(self, key, value):
        if self.main.loading: return
        bc.set_value(self.main.case["inputs"], key, value); self.main.inputs_changed()

    def refresh(self):
        for s in self.spins:
            key, scale = s.field[0], s.field[3]
            s.blockSignals(True); setv(s, bc.get_value(self.main.case["inputs"], key) * scale); s.blockSignals(False)


class DimensionTab(QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main; self.spins = []
        left = QWidget(); ll = QVBoxLayout(left); ll.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout(); top.addWidget(QLabel("Start from"))
        self.preset = QComboBox(); self.preset.addItems(["B.F. (A) — Muchi 1967, Fig. 5", "B.F. (D) — Muchi 1967, Fig. 5"])
        btn = QPushButton("Load shape"); btn.setObjectName("secondary"); btn.clicked.connect(self.load_preset_shape)
        top.addWidget(self.preset, 1); top.addWidget(btn); ll.addLayout(top)
        for title, fields in bc.GEOMETRY_FIELDS.items():
            box = QGroupBox(title); form = QFormLayout(box)
            for f in fields:
                s = spin_for(f, self.changed); self.spins.append(s); lab = QLabel(f[1]); lab.setToolTip(f[8]); form.addRow(lab, s)
            ll.addWidget(box)
        self.left_layout = ll
        ll.addStretch(1)
        self.plot = PlotPanel(figsize=(3.6, 5.6), toolbar=False); self.ax = self.plot.fig.add_subplot(111)
        self.plot.setMinimumWidth(320)
        right = QWidget(); rl = QVBoxLayout(right); rl.setContentsMargins(0, 0, 0, 0)
        box = QGroupBox("Calculated from the shape"); self.calc = QFormLayout(box); self.calc_labels = {}
        for k, lab in [("H", "Height stock line → tuyere"), ("volume", "Working volume"), ("wall_area", "Wall area"),
                       ("shaft_angle", "Shaft angle"), ("bosh_angle", "Bosh angle"), ("Qw", "Wall heat loss Q_w (Eq. 106)")]:
            v = QLabel("–"); v.setAlignment(Qt.AlignRight); self.calc_labels[k] = v; self.calc.addRow(QLabel(lab), v)
        rl.addWidget(box)
        self.valid = QLabel(); self.valid.setWordWrap(True); rl.addWidget(self.valid)
        note = QLabel("The shape sets the area of every slice, the wall area and the wall heat loss. "
                      "The charge rates stay the same, so a bigger furnace means the solids stay longer inside.")
        note.setWordWrap(True); note.setObjectName("hint"); rl.addWidget(note); rl.addStretch(1)
        lay = QHBoxLayout(self)
        lay.addWidget(scroll(left), 4); lay.addWidget(card(self.plot, "Shape preview (grey = preset)"), 4); lay.addWidget(right, 3)

    def changed(self, key, value):
        if self.main.loading: return
        self.main.case["geometry"][key] = value; self.update_preview(); self.main.inputs_changed()

    def load_preset_shape(self):
        f = "A" if self.preset.currentIndex() == 0 else "D"
        self.main.case["geometry"] = dict(bc.preset_case(f)["geometry"]); self.refresh(); self.main.inputs_changed()

    def refresh(self):
        for s in self.spins:
            s.blockSignals(True); setv(s, self.main.case["geometry"][s.field[0]]); s.blockSignals(False)
        self.preset.blockSignals(True); self.preset.setCurrentIndex(0 if self.main.case.get("preset", "A") == "A" else 1)
        self.preset.blockSignals(False)
        self.update_preview()

    def update_preview(self):
        g = self.main.case["geometry"]
        if g["L_throat"] >= g["L_shaft"]:
            self.valid.setText("The straight throat must be shorter than 'Stock line → top of belly'."); restyle(self.valid, "warn")
            return
        sn = bc.shape_numbers(g)
        ref = bc.shape_numbers(bc.preset_case("A" if self.preset.currentIndex() == 0 else "D")["geometry"])["geo"]
        bp.draw_shape(self.ax, sn["geo"], ref_geo=ref); self.plot.fig.tight_layout(); self.plot.draw()
        self.calc_labels["H"].setText(f"{sn['H']:.2f} m"); self.calc_labels["volume"].setText(f"{sn['volume']:.0f} m³")
        self.calc_labels["wall_area"].setText(f"{sn['wall_area']:.0f} m²")
        self.calc_labels["shaft_angle"].setText(bc.deg_min(sn["shaft_angle"]))
        self.calc_labels["bosh_angle"].setText(bc.deg_min(sn["bosh_angle"]))
        self.calc_labels["Qw"].setText(f"{sn['Qw'] / 1e6:.2f} × 10⁶ kcal/hr")
        probs = [msg for lvl, msg in bc.validate(self.main.case) if msg.startswith("Furnace Dimension")]
        self.valid.setText("\n".join(p.split(": ", 1)[1] for p in probs) if probs else "Shape is valid.")
        restyle(self.valid, "warn" if probs else "ok")


class RawMaterialTab(QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main; self.library = bc.full_library(); self.current = "ore"; self.comp_spins = {}
        # ---- left: material list with rates
        self.table = QTableWidget(len(bc.ALL_MATERIALS), 2)
        self.table.setHorizontalHeaderLabels(["Material", "Rate (t/hr)"])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False); self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection); self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.rate_spins = {}
        for i, mm in enumerate(bc.ALL_MATERIALS):
            out = mm in bc.OUTPUTS
            it = QTableWidgetItem(mm["name"] + ("   (output)" if out else "")); self.table.setItem(i, 0, it)
            if out: it.setForeground(QBrush(QColor("#586174")))
            if mm["rate"]:
                s = QDoubleSpinBox(); s.setDecimals(3); s.setRange(0, 5000); s.setSingleStep(0.5); s.setKeyboardTracking(False)
                s.setAlignment(Qt.AlignRight); s.setFrame(False)
                s.valueChanged.connect(lambda v, k=mm["rate"]: self.rate_changed(k, v)); self.rate_spins[mm["rate"]] = s
                self.table.setCellWidget(i, 1, s)
            else:
                it2 = QTableWidgetItem("from balance"); it2.setForeground(QBrush(QColor("#586174"))); self.table.setItem(i, 1, it2)
        self.table.setColumnWidth(1, 120); self.table.setMinimumWidth(330)
        self.table.currentCellChanged.connect(lambda r, c, pr, pc: self.select(bc.ALL_MATERIALS[r]["key"]) if r >= 0 else None)
        # ---- right: analysis
        right = QWidget(); rl = QVBoxLayout(right); rl.setContentsMargins(0, 0, 0, 0)
        head = QHBoxLayout(); self.title = section_label("–"); self.badge = QLabel("Modified"); self.badge.setObjectName("badge")
        head.addWidget(self.title); head.addWidget(self.badge); head.addStretch(1); rl.addLayout(head)
        ctl = QHBoxLayout(); ctl.addWidget(QLabel("Analysis from library"))
        self.lib = QComboBox(); self.lib.setMinimumWidth(260); self.lib.activated.connect(self.library_chosen); ctl.addWidget(self.lib)
        self.modify = QCheckBox("Modify analysis"); self.modify.toggled.connect(self.modify_toggled); ctl.addWidget(self.modify)
        self.reset = QPushButton("Reset to library"); self.reset.setObjectName("secondary"); self.reset.clicked.connect(self.reset_clicked)
        self.save_new = QPushButton("Save as new…"); self.save_new.setObjectName("secondary"); self.save_new.clicked.connect(self.save_clicked)
        ctl.addWidget(self.reset); ctl.addWidget(self.save_new); ctl.addStretch(1); rl.addLayout(ctl)
        self.ana = QTableWidget(0, 4); self.ana.setHorizontalHeaderLabels(["Component", "Library (wt %)", "Used (wt %)", "Change"])
        self.ana.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch); self.ana.verticalHeader().setVisible(False)
        self.ana.setEditTriggers(QAbstractItemView.NoEditTriggers); self.ana.setSelectionMode(QAbstractItemView.NoSelection)
        rl.addWidget(self.ana, 1)
        self.fixed = QLabel(); self.fixed.setObjectName("hint"); rl.addWidget(self.fixed)
        self.sum = QLabel(); self.sum.setWordWrap(True); self.sum.setObjectName("ok"); rl.addWidget(self.sum)
        lay = QHBoxLayout(self); lay.addWidget(card(self.table, "Charge materials and outputs"), 2); lay.addWidget(card(right), 3)

    # ---------- material list
    def refresh(self):
        inp = self.main.case["inputs"]
        for k, s in self.rate_spins.items():
            s.blockSignals(True); setv(s, inp[k] / 1e3); s.blockSignals(False)
        self.library = bc.full_library()
        row = next(i for i, mm in enumerate(bc.ALL_MATERIALS) if mm["key"] == self.current)
        self.table.blockSignals(True); self.table.selectRow(row); self.table.blockSignals(False)
        self.select(self.current)

    def rate_changed(self, key, value):
        if self.main.loading: return
        self.main.case["inputs"][key] = value * 1e3; self.main.inputs_changed()

    def select(self, key):
        self.current = key; mm = bc.material(key); inp = self.main.case["inputs"]
        self.title.setText(f"{mm['name']} — chemical analysis")
        has = bool(mm["comps"])
        for w in (self.lib, self.modify, self.reset, self.save_new, self.ana): w.setVisible(has)
        self.fixed.setVisible(not has); self.sum.setVisible(has); self.badge.setVisible(False)
        if not has:
            self.fixed.setText(f"Fixed composition: {mm['fixed']} (only the rate is an input)."); return
        src = self.main.case["material_source"].get(key, "")
        self.lib.blockSignals(True); self.lib.clear(); self.lib.addItems(list(self.library.get(key, {}).keys()))
        if src in self.library.get(key, {}): self.lib.setCurrentText(src)
        self.lib.blockSignals(False)
        used = bc.analysis_of(inp, key); libv = self.library.get(key, {}).get(self.lib.currentText(), used)
        modified = any(abs(used.get(c, 0) - libv.get(c, 0)) > 1e-9 for c in mm["comps"])
        self.modify.blockSignals(True); self.modify.setChecked(modified); self.modify.blockSignals(False)
        self.fill_table(); self.badge.setVisible(modified)

    def fill_table(self):
        key = self.current; mm = bc.material(key); inp = self.main.case["inputs"]
        used = bc.analysis_of(inp, key); libv = self.library.get(key, {}).get(self.lib.currentText(), used)
        fe_used, tot_used, how = bc.oxide_summary(key, used); fe_lib, tot_lib, _ = bc.oxide_summary(key, libv)
        comps = mm["comps"]; n = len(comps) + (1 if fe_used is not None else 0)
        self.ana.setRowCount(n); self.comp_spins = {}
        edit = self.modify.isChecked()
        for i, c in enumerate(comps):
            self.ana.setItem(i, 0, QTableWidgetItem(bc.COMP_LABEL.get(c, c)))
            li = QTableWidgetItem(f"{100 * libv.get(c, 0):.3f}"); li.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            li.setForeground(QBrush(QColor("#586174"))); self.ana.setItem(i, 1, li)
            s = QDoubleSpinBox(); s.setDecimals(3); s.setRange(0, 100); s.setSingleStep(0.1); s.setKeyboardTracking(False)
            s.setAlignment(Qt.AlignRight); setv(s, 100 * used.get(c, 0)); s.setEnabled(edit)
            s.valueChanged.connect(lambda v, cc=c: self.comp_changed(cc, v)); self.ana.setCellWidget(i, 2, s); self.comp_spins[c] = s
            d = 100 * (used.get(c, 0) - libv.get(c, 0))
            di = QTableWidgetItem("—" if abs(d) < 1e-6 else f"{d:+.3f}"); di.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            if abs(d) >= 1e-6:
                di.setForeground(QBrush(QColor("#8A4B00"))); f = di.font(); f.setBold(True); di.setFont(f)
                self.ana.item(i, 0).setBackground(QBrush(QColor("#FFF8EE")))
            self.ana.setItem(i, 3, di)
        if fe_used is not None:
            r = len(comps)
            for col, txt in enumerate(["Fe₂O₃ (calculated)", f"{100 * fe_lib:.3f}", f"{100 * fe_used:.3f}", "from Total Fe and FeO"]):
                it = QTableWidgetItem(txt); it.setForeground(QBrush(QColor("#586174"))); it.setBackground(QBrush(QColor("#FAFBFC")))
                if col in (1, 2): it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.ana.setItem(r, col, it)
        rest = 100 * (1 - tot_used)
        if tot_used > 1.0005:
            self.sum.setText(f"Sum {100 * tot_used:.2f} % is more than 100 %. Please check the analysis."); restyle(self.sum, "warn")
        else:
            self.sum.setText(f"Sum {100 * tot_used:.2f} % ({how}). The rest ({rest:.2f} %) is moisture, volatiles, loss on ignition or minor elements.")
            restyle(self.sum, "ok")

    def comp_changed(self, comp, value):
        a = bc.analysis_of(self.main.case["inputs"], self.current); a[comp] = value / 100
        bc.set_analysis(self.main.case["inputs"], self.current, a)
        self.fill_table(); self.badge.setVisible(True); self.main.inputs_changed()

    def library_chosen(self, _):
        name = self.lib.currentText(); key = self.current
        if self.badge.isVisible() and QMessageBox.question(self, APP_NAME, "Replace your modified analysis with this library entry?") != QMessageBox.Yes:
            self.select(key); return
        bc.set_analysis(self.main.case["inputs"], key, self.library[key][name])
        self.main.case["material_source"][key] = name; self.select(key); self.main.inputs_changed()

    def modify_toggled(self, on):
        for s in self.comp_spins.values(): s.setEnabled(on)
        if not on and self.badge.isVisible():
            self.reset_clicked()

    def reset_clicked(self):
        key = self.current; name = self.lib.currentText()
        if name in self.library.get(key, {}):
            bc.set_analysis(self.main.case["inputs"], key, self.library[key][name])
        self.modify.blockSignals(True); self.modify.setChecked(False); self.modify.blockSignals(False)
        self.select(key); self.main.inputs_changed()

    def save_clicked(self):
        name, ok = QInputDialog.getText(self, "Save analysis", f"Name for this {bc.material(self.current)['name']} analysis:")
        if not ok or not name.strip(): return
        user = bc.load_user_library(); user.setdefault(self.current, {})[name.strip()] = bc.analysis_of(self.main.case["inputs"], self.current)
        bc.save_user_library(user); self.library = bc.full_library()
        self.main.case["material_source"][self.current] = f"{name.strip()} (mine)"; self.select(self.current)


class ParameterTab(FormTab):
    def __init__(self, main):
        super().__init__(main, bc.PARAMETER_FIELDS, intro="Bed, particle and thermal data. Values marked 'Assumed' in the tooltips are "
                         "not given in the paper. Hover over a name for more information.")
        row = QHBoxLayout()
        b = QPushButton("Calculate C_h0 and C_L0 from the raw material"); b.setObjectName("secondary"); b.clicked.connect(self.calc)
        self.calc_info = QLabel(); self.calc_info.setObjectName("hint")
        row.addWidget(b); row.addWidget(self.calc_info, 1); self.extra.addLayout(row)

    def refresh(self):
        super().refresh()
        ch0, cl0 = bc.ch0_from_raw_material(self.main.case["inputs"])
        self.calc_info.setText(f"From the raw material: C_h0 = {ch0:.3f}, C_L0 = {cl0:.4f} kmol/m³ "
                               "(all Fe of ore and Mn ore as Fe₂O₃; CaO of limestone as CaCO₃).")

    def calc(self):
        ch0, cl0 = bc.ch0_from_raw_material(self.main.case["inputs"])
        self.main.case["inputs"]["Ch0"] = ch0; self.main.case["inputs"]["CL0"] = cl0
        self.refresh(); self.main.inputs_changed()


class ModelSolverTab(QWidget):
    def __init__(self, main):
        super().__init__()
        self.main = main
        inner = QWidget(); g = QGridLayout(inner)
        box = QGroupBox("Model settings"); form = QFormLayout(box)
        self.k2 = QComboBox(); self.k2.addItems(list(bc.K2_MODELS)); self.k2.currentIndexChanged.connect(self.k2_changed)
        self.k2.setToolTip("Rate constant of the solution-loss reaction R2 (C + CO₂ → 2CO).")
        form.addRow(QLabel("Solution-loss rate constant k₂"), self.k2)
        self.press = QCheckBox("use the real gas pressure in the rate equations (Paper 4)")
        self.press.setToolTip("The 1967 paper uses concentrations at 1 atm (273 x / 22.4 t)."); self.press.toggled.connect(self.press_changed)
        form.addRow(QLabel("Pressure in the rates"), self.press)
        self.model_spins = []
        for f in bc.MODEL_FIELDS["Model settings"]:
            s = spin_for(f, self.model_changed); self.model_spins.append(s); lab = QLabel(f[1]); lab.setToolTip(f[8]); form.addRow(lab, s)
        g.addWidget(box, 0, 0, Qt.AlignTop)
        # ---- 1970 additions
        box3 = QGroupBox("1970 additions (Yagi & Muchi): set by the Model choice, change them one by one if you like")
        f3 = QFormLayout(box3)
        self.version_info = QLabel(); self.version_info.setWordWrap(True); self.version_info.setObjectName("hint"); f3.addRow(self.version_info)
        self.wgs = QCheckBox("water gas shift CO + H₂O → CO₂ + H₂ as a rate R7 (1970a Eqs. 6–8); off = equilibrium (1967)")
        self.wgs.toggled.connect(lambda on: self.switch_changed("wgs_rate", bool(on))); f3.addRow(QLabel("Water gas shift"), self.wgs)
        self.sil = QCheckBox("silica reduction SiO₂ + 2C → Si + 2CO in the molten zone, R8 (1970a Eqs. 1–4)")
        self.sil.toggled.connect(lambda on: self.switch_changed("silica", bool(on))); f3.addRow(QLabel("Silica reduction"), self.sil)
        self.cs = QComboBox(); self.cs.addItems(list(bc.CS_MODELS))
        self.cs.currentIndexChanged.connect(lambda i: self.switch_changed("cs_model", list(bc.CS_MODELS.values())[i]))
        f3.addRow(QLabel("Solid specific heat C_s"), self.cs)
        self.hp = QComboBox(); self.hp.addItems(list(bc.HP_MODELS))
        self.hp.currentIndexChanged.connect(lambda i: self.switch_changed("hp_model", list(bc.HP_MODELS.values())[i]))
        f3.addRow(QLabel("Gas–solid heat transfer h_p"), self.hp)
        for f in bc.MODEL_FIELDS["1970 additions (models 1970a and 1970b)"]:
            s = spin_for(f, self.model_changed); self.model_spins.append(s); lab = QLabel(f[1]); lab.setToolTip(f[8]); f3.addRow(lab, s)
        g.addWidget(box3, 2, 0, 1, 2, Qt.AlignTop)
        box2 = QGroupBox("Solver"); form2 = QFormLayout(box2); self.solver_spins = []
        for f in bc.SOLVER_FIELDS:
            s = spin_for(f, self.solver_changed); self.solver_spins.append(s); lab = QLabel(f[1]); lab.setToolTip(f[8]); form2.addRow(lab, s)
        self.warm = QCheckBox("start from the last result (much faster)"); self.warm.toggled.connect(self.warm_changed)
        form2.addRow(QLabel("Warm start"), self.warm)
        g.addWidget(box2, 0, 1, Qt.AlignTop)
        info = QLabel("<b>How the solver works.</b> The gas is known at the tuyeres and the solids at the top, so the model "
                      "repeats sweeps: solids top → bottom (with the melting stage), gas bottom → top, pressure top → bottom. "
                      "It stops when the temperature profile has changed less than the tolerance compared with the profile "
                      "'Sweeps compared' sweeps earlier. The default settings (201 points, 0.3 K, 30 sweeps) reproduce the notebook.")
        info.setWordWrap(True); info.setObjectName("hint"); g.addWidget(info, 1, 0, 1, 2)
        # ---- heat balance method (hot metal temperature)
        box4 = QGroupBox("Heat balance method (hot metal temperature)"); f4 = QFormLayout(box4)
        h4 = QLabel("<b>Coupled (v5)</b>: the hearth pool energy balance, and what the hearth takes or gives is taken from or added "
                    "to the bosh gas (heat picked up near the raceway, hearth CO at the hot metal temperature), so nothing is "
                    "counted twice. In Estimate mode the ore rate is found so that the hot metal leaves at the target temperature. "
                    "<b>Paper (v4)</b> and <b>Rist (v4)</b> are the methods of version 4, kept for comparison.")
        h4.setWordWrap(True); h4.setObjectName("hint"); f4.addRow(h4)
        self.method = QComboBox(); self.method.addItems(list(bc.HEAT_METHODS))
        self.method.currentIndexChanged.connect(lambda i: self.switch_changed("heat_method", list(bc.HEAT_METHODS.values())[i]))
        f4.addRow(QLabel("Method"), self.method)
        for f in bc.RIST_FIELDS:
            s = spin_for(f, self.model_changed); self.model_spins.append(s); lab = QLabel(f[1]); lab.setToolTip(f[8]); f4.addRow(lab, s)
        self.consts = QLabel(); self.consts.setObjectName("hint"); self.consts.setWordWrap(True)
        self.cal_btn = QPushButton("Calibrate the hearth to the plant data…"); self.cal_btn.clicked.connect(main.calibrate_hearth)
        self.cal_btn.setToolTip("Runs the current case (Analyse, 1-D) a few times and sets the three hearth constants so that the "
                                "hot metal temperature, Si and Mn match the plant values of the case (pig iron inputs). Takes a few minutes.")
        f4.addRow(QLabel("Hearth constants (coupled)"), self.consts); f4.addRow(QLabel(""), self.cal_btn)
        g.addWidget(box4, 3, 0, 1, 2, Qt.AlignTop); g.setRowStretch(4, 1)
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.addWidget(scroll(inner))

    def refresh(self):
        inp = self.main.case["inputs"]; sol = self.main.case["solver"]
        ws = [self.k2, self.press, self.warm, self.wgs, self.sil, self.cs, self.hp, self.method] + self.model_spins + self.solver_spins
        for w in ws: w.blockSignals(True)
        idx = next((i for i, v in enumerate(bc.K2_MODELS.values()) if abs(v[1] - inp["k2_E"]) < 1), 0); self.k2.setCurrentIndex(idx)
        self.press.setChecked(bool(inp["pressure_in_rates"])); self.warm.setChecked(bool(sol.get("warm_start", True)))
        self.wgs.setChecked(bool(inp.get("wgs_rate", False))); self.sil.setChecked(bool(inp.get("silica", False)))
        self.cs.setCurrentIndex(list(bc.CS_MODELS.values()).index(inp.get("cs_model", "linear")))
        self.hp.setCurrentIndex(list(bc.HP_MODELS.values()).index(inp.get("hp_model", "single")))
        self.method.setCurrentIndex(list(bc.HEAT_METHODS.values()).index(inp.get("heat_method", "paper")))
        for s in self.model_spins: setv(s, inp[s.field[0]] * s.field[3])
        for s in self.solver_spins: setv(s, sol[s.field[0]])
        for w in ws: w.blockSignals(False)
        self.consts.setText(f"η_Si {inp.get('eta_Si', m.HEARTH_V5['eta_Si']):.4g} · η_Mn {inp.get('eta_Mn', m.HEARTH_V5['eta_Mn']):.4g} · "
                            f"φ (raceway heat) {inp.get('phi_rw', m.HEARTH_V5['phi_rw']):.3f}")
        model = inp.get("model", "1967"); mode = self.main.case.get("mode", "analyse")
        self.version_info.setText(f"<b>Model {bc.MODEL_LABELS[model]}:</b> {bc.MODEL_HELP[model]}<br>"
                                  f"<b>Mode {bc.MODE_LABELS[mode]}:</b> {bc.MODE_HELP[mode]}")

    def switch_changed(self, key, value):
        if self.main.loading: return
        self.main.case["inputs"][key] = value; self.main.inputs_changed()

    def k2_changed(self, i):
        A, E = list(bc.K2_MODELS.values())[i]; self.main.case["inputs"].update(k2_A=A, k2_E=E); self.main.inputs_changed()

    def press_changed(self, on):
        self.main.case["inputs"]["pressure_in_rates"] = bool(on); self.main.inputs_changed()

    def model_changed(self, key, value):
        if self.main.loading: return
        self.main.case["inputs"][key] = value; self.main.inputs_changed()

    def solver_changed(self, key, value):
        if self.main.loading: return
        self.main.case["solver"][key] = int(round(value)) if key in ("n_grid", "window", "max_iter") else value

    def warm_changed(self, on):
        self.main.case["solver"]["warm_start"] = bool(on)


class OverviewTab(QWidget):
    """Furnace and all streams, to scale (P&ID style). Inputs on the left, outputs (from the last run) on the right."""
    def __init__(self, main):
        super().__init__()
        self.main = main
        self.plot = PlotPanel(figsize=(13, 8.6)); lay = QVBoxLayout(self); lay.setContentsMargins(0, 6, 0, 0)
        self.note = QLabel("Inputs (left) follow the Setup tabs. Outputs (right) are filled in by the last run of this case.")
        self.note.setObjectName("hint"); lay.addWidget(self.note); lay.addWidget(self.plot, 1)

    def refresh(self):
        try:
            P = bc.params_from_case(self.main.case)
        except Exception:
            return
        run = self.main.runs[-1][2] if self.main.runs else None
        bp.plot_schematic(self.plot.fig, P, run, self.main.case.get("dim", "1D")); self.plot.draw()


class QuickTab(QWidget):
    """v7 simple view: pick a furnace, change the few inputs that matter, press Run."""
    def __init__(self, main):
        super().__init__()
        self.main = main; self.spins = []
        left = QWidget(); ll = QVBoxLayout(left); ll.setContentsMargins(0, 0, 0, 0); ll.setSpacing(10)
        fb = QGroupBox("1  Furnace"); fl = QVBoxLayout(fb); row = QHBoxLayout()
        self.fbtn = {}
        for f, text in [("A", "B.F. (A)"), ("D", "B.F. (D)")]:
            b = QPushButton(text); b.setCheckable(True); b.setObjectName("secondary"); b.clicked.connect(lambda _, k=f: self.pick(k))
            row.addWidget(b); self.fbtn[f] = b
        row.addStretch(1); fl.addLayout(row)
        h = QLabel("Plant data of Muchi (1967). Shape, burden analysis and all other settings come with the furnace.")
        h.setObjectName("hint"); h.setWordWrap(True); fl.addWidget(h); ll.addWidget(fb)
        self.boxes = {}
        for i, (title, fields) in enumerate(bc.SIMPLE_FIELDS.items()):
            box = QGroupBox(f"{i + 2}  {title}"); form = QFormLayout(box); form.setLabelAlignment(Qt.AlignLeft)
            for f in fields:
                sp = spin_for(f, self.changed); self.spins.append(sp); lab = QLabel(f[1]); lab.setToolTip(f[8]); form.addRow(lab, sp)
            self.boxes[title] = (box, form); ll.addWidget(box)
        self.est_note = QLabel("Estimate mode: the model finds the ore and coke rates, so they are not inputs here.")
        self.est_note.setObjectName("hint"); self.est_note.setWordWrap(True)
        self.boxes["Charge"][1].addRow(self.est_note)
        self.ring_box = QGroupBox("2-D"); rf = QFormLayout(self.ring_box); self.dim_rows = {}
        for f_ in bc.DIST_FIELDS["Burden distribution along the radius (2-D only)"][:2]:
            sp = spin_for(f_, self.changed); self.spins.append(sp); lab = QLabel(f_[1]); rf.addRow(lab, sp)
            self.dim_rows[f_[0]] = (lab, sp)
        self.ring_hint = QLabel(""); self.ring_hint.setObjectName("hint"); self.ring_hint.setWordWrap(True); rf.addRow(self.ring_hint)
        ll.addWidget(self.ring_box); ll.addStretch(1)
        self.plot = PlotPanel(figsize=(3.4, 5.2), toolbar=False); self.ax = self.plot.fig.add_subplot(111)
        self.plot.setMinimumWidth(300)
        right = QWidget(); rl = QVBoxLayout(right); rl.setContentsMargins(0, 0, 0, 0)
        self.info = QLabel(); self.info.setWordWrap(True); rl.addWidget(card(self.plot, "Furnace shape")); rl.addWidget(self.info)
        how = QLabel("<b>How to use</b><br>1. Pick a furnace.<br>2. Change the charge or the blast if you like.<br>"
                     "3. Choose 1-D or 2-D and the mode on the left, then press <b>Run</b>.<br><br>"
                     "Everything else (shape, burden analysis, charging, model and solver settings) is in the "
                     "<b>Expert view</b> (top right).")
        how.setWordWrap(True); how.setObjectName("hint"); rl.addWidget(how); rl.addStretch(1)
        lay = QHBoxLayout(self); lay.addWidget(scroll(left), 5); lay.addWidget(right, 3)

    def pick(self, f):
        self.main.load_preset(f)

    def changed(self, key, value):
        if self.main.loading: return
        bc.set_value(self.main.case["inputs"], key, value); self.main.inputs_changed()

    def refresh(self):
        inp = self.main.case["inputs"]; est = self.main.case.get("mode", "analyse") == "estimate"
        for sp in self.spins:
            sp.blockSignals(True); setv(sp, bc.get_value(inp, sp.field[0]) * sp.field[3]); sp.blockSignals(False)
            if sp.field[0] in ("W_ore", "W_coke"): sp.setEnabled(not est)
        self.est_note.setVisible(est)
        dim = self.main.case.get("dim", "1D")
        self.ring_box.setVisible(dim in ("2D", "2DY"))
        for key, (lab, sp) in self.dim_rows.items():
            on = (key == "n_rings") == (dim == "2D"); lab.setVisible(on); sp.setVisible(on)
        self.ring_box.setTitle("2-D grid (Yagi 1982)" if dim == "2DY" else "2-D rings")
        self.ring_hint.setText("Three steps: 1-D → 8 rings → Yagi grid (32 columns × 301 rows by default). Gas and pressure are "
                               "solved on the whole mesh; ore/coke layers; solids flow around a dead zone. About 30-40 min." if dim == "2DY" else
                               "Each ring is a 1-D column with its own share of the blast. 8 rings take about 4 min.")
        pre = self.main.case.get("preset", "A")
        for f, b in self.fbtn.items(): b.setChecked(f == pre)
        try:
            sn = bc.shape_numbers(self.main.case["geometry"])
            bp.draw_shape(self.ax, sn["geo"]); self.plot.fig.tight_layout(); self.plot.draw()
            self.info.setText(f"Height stock line → tuyeres {sn['H']:.1f} m · working volume {sn['volume']:.0f} m³")
        except Exception:
            pass

    def update_preview(self):
        self.refresh()


def field_box(title, fields, on_change, spins, intro=None):
    """A group box with one spin box per field spec (added to the list spins)."""
    box = QGroupBox(title); form = QFormLayout(box)
    if intro:
        lab = QLabel(intro); lab.setWordWrap(True); lab.setObjectName("hint"); form.addRow(lab)
    for f in fields:
        sp = spin_for(f, on_change); spins.append(sp); lab = QLabel(f[1]); lab.setToolTip(f[8]); form.addRow(lab, sp)
    return box, form


class FurnaceTab(QWidget):
    """Furnace dimensions + hearth inputs (the hearth group sits under the dimensions)."""
    def __init__(self, main):
        super().__init__()
        self.main = main; self.spins = []
        self.dimension = DimensionTab(main)
        (title, fields), = bc.HEARTH_FIELDS.items()
        box, form = field_box(title, fields, self.changed, self.spins,
                              "One well-mixed liquid pool. Hot metal and slag temperature and the hot metal C, Si, Mn are "
                              "RESULTS (not inputs).")
        self.on = QCheckBox("use the hearth model"); self.on.toggled.connect(self.on_toggled); form.addRow(QLabel("Hearth model"), self.on)
        ll = self.dimension.left_layout; ll.insertWidget(ll.count() - 1, box)
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.addWidget(self.dimension)

    def changed(self, key, value):
        if self.main.loading: return
        self.main.case["inputs"][key] = value; self.main.inputs_changed()

    def on_toggled(self, v):
        if self.main.loading: return
        self.main.case["inputs"]["hearth"] = bool(v); self.main.inputs_changed()

    def refresh(self):
        self.dimension.refresh()
        for sp in self.spins:
            sp.blockSignals(True); setv(sp, self.main.case["inputs"][sp.field[0]] * sp.field[3]); sp.blockSignals(False)
        self.on.blockSignals(True); self.on.setChecked(bool(self.main.case["inputs"].get("hearth", True))); self.on.blockSignals(False)

    def update_preview(self):
        self.dimension.update_preview()


class BurdenTab(QWidget):
    """Charge materials + calculated dust + burden distribution along the radius (2-D), in a side panel."""
    def __init__(self, main):
        super().__init__()
        self.main = main; self.spins = []
        self.raw = RawMaterialTab(main)
        side = QWidget(); sl = QVBoxLayout(side); sl.setContentsMargins(0, 0, 0, 0)
        box, _ = field_box("Top dust (calculated)", [bc.DUST_FIELD], self.changed, self.spins,
                           "The dust rate = this ratio × the charge, so it follows the charge.")
        sl.addWidget(box)
        (title, fields), = bc.DIST_FIELDS.items()
        box2, form2 = field_box(title, fields, self.changed, self.spins)
        self.prof = QComboBox(); self.prof.addItems(list(bc.OC_PROFILES)); self.prof.currentIndexChanged.connect(self.prof_changed)
        form2.insertRow(0, QLabel("Ore/coke ratio"), self.prof)
        sl.addWidget(box2); sl.addStretch(1)
        side.setMinimumWidth(340); side.setMaximumWidth(420)
        lay = QHBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.addWidget(self.raw, 1); lay.addWidget(scroll(side))

    def changed(self, key, value):
        if self.main.loading: return
        self.main.case["inputs"][key] = value; self.main.inputs_changed()

    def prof_changed(self, i):
        if self.main.loading: return
        self.main.case["inputs"]["oc_profile"] = list(bc.OC_PROFILES.values())[i]; self.main.inputs_changed()

    def refresh(self):
        self.raw.refresh()
        for sp in self.spins:
            sp.blockSignals(True); setv(sp, self.main.case["inputs"][sp.field[0]] * sp.field[3]); sp.blockSignals(False)
        self.prof.blockSignals(True)
        self.prof.setCurrentIndex(list(bc.OC_PROFILES.values()).index(self.main.case["inputs"].get("oc_profile", "uniform")))
        self.prof.blockSignals(False)


CHARGE_FIELDS = [
    ("chute_length", "Chute length", "m", 1, 2, 0.5, 8, 0.1, "Bell-less top: length of the rotating chute."),
    ("pivot_height", "Pivot above the stock line", "m", 1, 2, 0.2, 10, 0.1, "Height of the chute pivot (or bell bottom) above the stock line."),
    ("mu", "Friction on the chute", "", 1, 2, 0, 0.9, 0.05, "Friction coefficient between burden and chute or bell."),
    ("v0", "Entry velocity", "m/s", 1, 2, 0, 10, 0.1, "Velocity of the material entering the chute (or bell)."),
    ("repose_coke", "Angle of repose, coke", "°", 1, 1, 15, 50, 0.5, "Slope of a coke heap on the burden surface."),
    ("repose_ore", "Angle of repose, ore", "°", 1, 1, 15, 50, 0.5, "Slope of an ore heap."),
    ("bell_diameter", "Bell diameter", "m", 1, 2, 1, 10, 0.1, "Bell top only."),
    ("bell_angle", "Bell slope (from horizontal)", "°", 1, 1, 30, 75, 0.5, "Bell top only."),
    ("bell_length", "Sliding length on the bell", "m", 1, 2, 0.2, 4, 0.1, "Bell top only."),
]
MIX_COLS = [("share", "Share %", 100), ("size", "Size mm", 1000), ("TFe", "TFe %", 100), ("FeO", "FeO %", 100),
            ("SiO2", "SiO₂ %", 100), ("CaO", "CaO %", 100), ("Al2O3", "Al₂O₃ %", 100), ("MgO", "MgO %", 100)]


def _cell_float(table, i, j, default=0.0):
    it = table.item(i, j)
    try:
        return float(str(it.text()).replace(",", "."))
    except Exception:
        return default


class ChargingTab(QWidget):
    """v6: burden mix (sinter / pellets / lump ore) and the charging program (chute or bell) with a live preview."""
    def __init__(self, main):
        super().__init__()
        self.main = main; self.spins = []; self.busy = False
        left = QWidget(); ll = QVBoxLayout(left); ll.setContentsMargins(0, 0, 0, 0)
        # ---- burden mix
        mb = QGroupBox("Burden mix (v6)"); ml = QVBoxLayout(mb)
        h = QLabel("Iron-bearing materials and their share. When on, the ore analysis and size used by the model are the "
                   "share-weighted mix. Off = the ore analysis of the Burden tab (as in the paper).")
        h.setObjectName("hint"); h.setWordWrap(True); ml.addWidget(h)
        self.mix_on = QCheckBox("use the burden mix"); self.mix_on.toggled.connect(self.mix_toggled); ml.addWidget(self.mix_on)
        self.mix = QTableWidget(0, len(MIX_COLS) + 1)
        self.mix.setHorizontalHeaderLabels(["Material"] + [c[1] for c in MIX_COLS]); self.mix.verticalHeader().setVisible(False)
        self.mix.itemChanged.connect(self.mix_edited); self.mix.setMinimumHeight(150); ml.addWidget(self.mix)
        row = QHBoxLayout()
        for name in bc.BURDEN_TYPES:
            b = QPushButton(f"Add {name.lower()}"); b.clicked.connect(lambda _=False, n=name: self.add_material(n)); row.addWidget(b)
        rm = QPushButton("Remove selected"); rm.clicked.connect(self.remove_material); row.addWidget(rm); row.addStretch(1)
        ml.addLayout(row); ll.addWidget(mb)
        # ---- charging device
        dbox, dform = field_box("Charging device (v6)", CHARGE_FIELDS, self.setting_changed, self.spins,
                                "Not in the papers: typical values, change them for your furnace.")
        self.device = QComboBox(); self.device.addItems(["Bell-less top (rotating chute)", "Bell top"])
        self.device.currentIndexChanged.connect(self.device_changed); dform.insertRow(1, QLabel("Device"), self.device)
        ll.addWidget(dbox)
        # ---- program
        pbox = QGroupBox("Charging program: chute angle from the vertical and share of each dump"); pl = QHBoxLayout(pbox)
        self.prog = {}
        for mat in ("coke", "ore"):
            col = QVBoxLayout(); col.addWidget(QLabel(mat.capitalize()))
            t = QTableWidget(0, 2); t.setHorizontalHeaderLabels(["Angle °", "Share %"]); t.verticalHeader().setVisible(False)
            t.itemChanged.connect(lambda _it, mm=mat: self.prog_edited(mm)); t.setMinimumHeight(170); col.addWidget(t)
            rr = QHBoxLayout(); a = QPushButton("Add"); a.clicked.connect(lambda _=False, mm=mat: self.add_dump(mm))
            d = QPushButton("Remove"); d.clicked.connect(lambda _=False, mm=mat: self.remove_dump(mm)); rr.addWidget(a); rr.addWidget(d)
            col.addLayout(rr); pl.addLayout(col); self.prog[mat] = t
        ll.addWidget(pbox)
        use = QPushButton("Use this program for 2-D runs"); use.clicked.connect(self.use_for_2d); ll.addWidget(use)
        ll.addStretch(1)
        right = QWidget(); rl = QVBoxLayout(right); rl.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout(); top.addWidget(QLabel("Preview (one charge, steady state)")); top.addStretch(1)
        up = QPushButton("Update preview"); up.clicked.connect(self.preview); top.addWidget(up); rl.addLayout(top)
        self.plot = PlotPanel(figsize=(9, 4.4)); rl.addWidget(self.plot, 1)
        self.info = QLabel(""); self.info.setObjectName("hint"); self.info.setWordWrap(True); rl.addWidget(self.info)
        split = QSplitter(Qt.Horizontal); split.addWidget(scroll(left)); split.addWidget(right)
        split.setStretchFactor(0, 2); split.setStretchFactor(1, 3)
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 0, 0, 0); lay.addWidget(split)

    # ---- helpers
    def inp(self):
        return self.main.case["inputs"]

    def ch(self):
        import bfcharge
        c = self.inp().setdefault("charging", {})
        c.setdefault("program", {k: [list(x) for x in v] for k, v in bfcharge.DEFAULT_PROGRAM.items()})
        c.setdefault("settings", dict(bfcharge.DEFAULTS))
        return c

    def mix_state(self):
        return self.inp().setdefault("burden_mix", dict(on=False, ref_dp=self.inp().get("dp_ore", 0.019),
                                                         ref_N=self.inp().get("N_ore", 4.49e4), materials=[]))

    # ---- burden mix
    def mix_toggled(self, v):
        if self.main.loading or self.busy: return
        self.mix_state()["on"] = bool(v); self.main.inputs_changed()

    def add_material(self, name):
        t = bc.BURDEN_TYPES[name]
        self.mix_state()["materials"].append(dict(name=name, share=0.0, size=t["size"], analysis=dict(t["analysis"])))
        self.refresh_mix(); self.main.inputs_changed()

    def remove_material(self):
        r = self.mix.currentRow() if hasattr(self.mix, "currentRow") else -1
        mats = self.mix_state()["materials"]
        if isinstance(r, int) and 0 <= r < len(mats):
            mats.pop(r); self.refresh_mix(); self.main.inputs_changed()

    def mix_edited(self, *_):
        if self.busy or self.main.loading: return
        mats = self.mix_state()["materials"]
        for i, mt in enumerate(mats):
            it = self.mix.item(i, 0)
            try: mt["name"] = str(it.text())
            except Exception: pass
            for j, (key, _, sc) in enumerate(MIX_COLS, start=1):
                v = _cell_float(self.mix, i, j, None)
                if v is None: continue
                if key in ("share", "size"): mt[key] = v / sc
                else: mt["analysis"][key] = v / sc
        self.main.inputs_changed()

    def refresh_mix(self):
        self.busy = True
        bm = self.mix_state(); mats = bm["materials"]
        self.mix_on.setChecked(bool(bm.get("on")))
        self.mix.setRowCount(len(mats))
        for i, mt in enumerate(mats):
            self.mix.setItem(i, 0, QTableWidgetItem(mt["name"]))
            for j, (key, _, sc) in enumerate(MIX_COLS, start=1):
                v = mt[key] if key in ("share", "size") else mt["analysis"].get(key, 0.0)
                self.mix.setItem(i, j, QTableWidgetItem(f"{v * sc:.4g}"))
        self.busy = False

    # ---- charging
    def setting_changed(self, key, value):
        if self.main.loading or self.busy: return
        self.ch()["settings"][key] = value; self.main.inputs_changed()

    def device_changed(self, i):
        if self.main.loading or self.busy: return
        self.ch()["settings"]["device"] = "chute" if i == 0 else "bell"; self.main.inputs_changed(); self.preview()

    def add_dump(self, mat):
        self.ch()["program"][mat].append([40.0, 0.1]); self.refresh_prog(); self.main.inputs_changed()

    def remove_dump(self, mat):
        t = self.prog[mat]; r = t.currentRow() if hasattr(t, "currentRow") else -1
        p = self.ch()["program"][mat]
        if isinstance(r, int) and 0 <= r < len(p) and len(p) > 1:
            p.pop(r); self.refresh_prog(); self.main.inputs_changed()

    def prog_edited(self, mat):
        if self.busy or self.main.loading: return
        t = self.prog[mat]; p = self.ch()["program"][mat]
        for i, d in enumerate(p):
            a, w = _cell_float(t, i, 0, None), _cell_float(t, i, 1, None)
            if a is not None: d[0] = a
            if w is not None: d[1] = w / 100.0
        self.main.inputs_changed()

    def refresh_prog(self):
        self.busy = True
        for mat, t in self.prog.items():
            p = self.ch()["program"].get(mat, [])
            t.setRowCount(len(p))
            for i, (a, w) in enumerate(p):
                t.setItem(i, 0, QTableWidgetItem(f"{a:.1f}")); t.setItem(i, 1, QTableWidgetItem(f"{100 * w:.1f}"))
        self.busy = False

    def use_for_2d(self):
        self.inp()["oc_profile"] = "charging"; self.main.inputs_changed(); self.main.setup.burden.refresh()
        self.main.status.setText("2-D runs now use the burden distribution of the charging program.")

    def preview(self):
        try:
            import bfcharge
            P = bc.params_from_case(self.main.case); prof = bfcharge.profile_for(P)
            bp.plot_charging(self.plot.fig, prof, int(self.inp().get("n_rings", 8))); self.plot.draw()
            land = ", ".join(f"{k}: {v / prof['r'][-1]:.2f}" for k, v in prof["landing"].items())
            self.info.setText(f"Landing points (r/R): {land}. Mean layer per charge {prof['mean_thickness']:.2f} m.")
        except Exception as e:
            self.info.setText(f"Preview not possible: {e}")

    def refresh(self):
        self.busy = True
        st = self.ch()["settings"]
        for sp in self.spins:
            sp.blockSignals(True); setv(sp, float(st.get(sp.field[0], 0.0)) * sp.field[3]); sp.blockSignals(False)
        self.device.blockSignals(True); self.device.setCurrentIndex(0 if st.get("device", "chute") == "chute" else 1)
        self.device.blockSignals(False)
        self.busy = False
        self.refresh_mix(); self.refresh_prog(); self.preview()


class SetupPage(QWidget):
    def __init__(self, main):
        super().__init__()
        self.tabs = QTabWidget()
        self.overview = OverviewTab(main); self.furnace = FurnaceTab(main); self.dimension = self.furnace
        self.burden = BurdenTab(main); self.raw = self.burden.raw
        self.operation = FormTab(main, bc.OPERATION_FIELDS, intro="Blast, injection (oil rate and analysis in the Burden tab), top "
                                 "pressure, tuyeres and pulverised coal. The raceway gas, flame temperature, tuyere velocity "
                                 "and raceway depth are calculated from these.")
        self.parameter = ParameterTab(main); self.model = ModelSolverTab(main); self.charging = ChargingTab(main)
        self.quick = QuickTab(main)
        adv = QWidget(); al = QVBoxLayout(adv); al.setContentsMargins(0, 0, 0, 0)
        note = QLabel("You normally do not need to change anything here: the presets set it. Bed and particle data, model "
                      "switches, the heat balance method and the solver.")
        note.setObjectName("hint"); note.setWordWrap(True); al.addWidget(note)
        sub = QTabWidget(); sub.addTab(self.model, "Model && solver"); sub.addTab(self.parameter, "Bed && particles"); al.addWidget(sub, 1)
        for w, name in [(self.quick, "Quick setup"), (self.overview, "Overview"), (self.furnace, "Furnace"), (self.burden, "Burden"),
                        (self.charging, "Charging && mix"), (self.operation, "Tuyeres && PCI"), (adv, "Advanced")]:
            self.tabs.addTab(w, name)
        self.tabs.currentChanged.connect(lambda i: self.overview.refresh() if self.tabs.widget(i) is self.overview else None)

    def set_simple(self, on):
        """v7: the simple view shows only Quick setup; the expert view shows every tab."""
        for i in range(self.tabs.count()):
            set_tab_visible(self.tabs, i, (not on) or self.tabs.widget(i) is self.quick)
        if on: self.tabs.setCurrentWidget(self.quick)
        self.tabs.tabBar().setVisible(not on)
        lay = QVBoxLayout(self); lay.setContentsMargins(16, 10, 16, 10); lay.addWidget(self.tabs)

    def refresh(self):
        for t in (self.furnace, self.burden, self.charging, self.operation, self.parameter, self.model, self.quick, self.overview): t.refresh()


# ============================================================================= PROGRESS
class ProgressPage(QWidget):
    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self); lay.setContentsMargins(16, 12, 16, 12)
        status = QFrame(); status.setObjectName("card"); sl = QVBoxLayout(status)
        row = QHBoxLayout(); self.title = section_label("No run yet. Press ▶ Run model."); row.addWidget(self.title); row.addStretch(1)
        self.info = {}
        for k in ["sweep", "elapsed", "T₀ now", "change"]:
            lab = QLabel(f"{k}: –"); lab.setObjectName("hint"); self.info[k] = lab; row.addWidget(lab); row.addSpacing(14)
        sl.addLayout(row)
        self.bar = QProgressBar(); self.bar.setRange(0, 100); self.bar.setTextVisible(False); sl.addWidget(self.bar)
        hint = QLabel("The bar follows the convergence (how close the change is to the stop line), not the sweep count.")
        hint.setObjectName("hint"); sl.addWidget(hint)
        lay.addWidget(status)
        self.plot = PlotPanel(figsize=(13, 4.4)); self.live = bp.LivePlots(self.plot.fig)
        lay.addWidget(card(self.plot), 1)
        self.log = QPlainTextEdit(); self.log.setReadOnly(True); self.log.setMaximumHeight(140)
        self.log.setFont(QFont("Consolas", 9)); lay.addWidget(card(self.log, "Log"))
        self.t_start = 0; self.d_first = None; self.tol = 0.3; self.last_logged = -1; self.start_args = None; self.last = None

    def start(self, name, P, solver, warm, mode="analyse"):
        self.title.setText(f"Solving {name} …"); self.bar.setValue(0); self.t_start = time.time(); self.d_first = None
        self.tol = float(solver["drift_tol"]); self.last_logged = -1
        self.start_args = (P["geo"]["H"], self.tol, int(solver["max_iter"])); self.last = None
        self.live.start(*self.start_args); self.plot.draw()
        mb = m.overall_material_balance(P); rw = m.raceway_conditions(P)
        self.write(f"boundary conditions: T_m {rw['Tm']:.0f} K, x₁ {rw['x1']:.3f}, F₁ {rw['F1']:.3e} Nm³/hr, "
                   f"top gas (overall balance) x₀ {mb['x0']:.3f}, y₀ {mb['y0']:.3f}")
        self.write("warm start from the last result" if warm else "cold start (straight-line first guess)")
        self.write(f"model {bc.MODEL_LABELS.get(P.get('model', '1967'))} · mode {bc.MODE_LABELS.get(mode, mode)}")
        if mode == "estimate":
            self.write("estimate: the furnace is solved several times while the ore and coke rates are corrected "
                       "(each step restarts the sweep count)")

    def write(self, text):
        self.log.appendPlainText(f"{time.time() - self.t_start:6.1f} s  {text}")

    def update(self, d):
        if "stage" in d:                                     # v9: step 1, 2 or 3 of the Yagi grid run
            self.title.setText(f"Step {d['stage']} of 3: {d['text']} …"); self.write(f"── step {d['stage']} of 3: {d['text']}")
            self.bar.setValue(0); self.d_first = None
            return
        if "grid_sweep" in d:                                # v8.1 grid: one sweep (solids, rates, pressure, gas) done
            r = d["row"]; it = d["grid_sweep"]; drift = r.get("drift", float("inf"))
            self.title.setText(f"2-D grid (Yagi 1982): sweep {it + 1}, {d['n']} columns …")
            self.info["sweep"].setText(f"grid sweep: {it + 1}")
            self.info["elapsed"].setText(f"elapsed: {time.time() - self.t_start:.0f} s")
            if np.isfinite(drift):
                self.bar.setValue(int(max(0, min(100, 100 * (1 - np.log10(max(drift, 0.3) / 0.3) / 2.5)))))
            if it % 10 == 0:
                self.write(f"grid sweep {it}: T0 {r['T0']:.1f} K, pressure drop {r['dp']:.0f} kgf/m², "
                           f"{100 * r['lateral']:.0f} % of the gas changes column, drift {drift:.2f} K")
            return
        if "split" in d:                                     # 2-D: one gas split done (all rings solved)
            sp = d["split"]
            self.write(f"2-D gas split {sp['step']}: gas shares {', '.join(f'{100 * g:.1f}' for g in sp['gas_share'])} %, "
                       f"pressure drops {', '.join(f'{x:.0f}' for x in sp['dp'])} kgf/m², largest difference {100 * sp['err']:.1f} %")
            return
        if "split_start" in d:                               # 2-D: a gas split starts
            how = f"{d['workers']} rings at the same time" if d["workers"] > 1 else "one ring after the other"
            self.title.setText(f"2-D: gas split {d['split_start'] + 1}{' (final)' if d['final'] else ''}: solving {d['n']} rings ({how}) …")
            self.write(f"2-D gas split {d['split_start'] + 1}{' (final, full tolerance)' if d['final'] else ''}: {d['n']} rings, {how}")
            self.bar.setValue(0); self.done_rings = 0
            return
        if "ring_done" in d:                                 # 2-D (parallel): one ring finished
            self.done_rings = getattr(self, "done_rings", 0) + 1
            self.bar.setValue(int(100 * self.done_rings / d["n"]))
            self.info["sweep"].setText(f"rings done: {self.done_rings} / {d['n']}")
            self.info["elapsed"].setText(f"elapsed: {time.time() - self.t_start:.0f} s")
            self.write(f"ring {d['ring_done'] + 1} done: top gas {d['T0']:.0f} K ({d['sweeps']} sweeps)")
            return
        if "ring" in d:                                      # 2-D: a ring starts
            if d["ring"] < 0:
                self.title.setText("2-D: first guess (whole furnace as 1-D) …")
                self.write("2-D: solving the whole furnace once as a first guess" + (" for the grid" if d.get("grid") else " for all rings"))
            else:
                self.title.setText(f"2-D: gas split {d['step'] + 1}, ring {d['ring'] + 1} of {d['n']} (1 = centre) …")
            self.d_first = None
            return
        if "outer" in d:                                     # estimate mode: one charge step done
            o = d["outer"]
            self.write(f"charge step {o['step'] + 1}: ore {o['W_ore'] / 1e3:.1f} t/hr, coke {o['W_coke'] / 1e3:.2f} t/hr "
                       f"(carbon balance needs {o['W_coke_needed'] / 1e3:.2f}) → f_s at tuyere {o['fs_tuyere']:.4f}, "
                       f"pig iron {o['Wp'] / 1e3:.1f} t/hr, T₀ {o['T0']:.1f} K")
            self.title.setText(f"Estimate: finding the charge rates … (step {o['step'] + 2})"); self.d_first = None
            return
        h = d["hist"][-1]; it = d["it"]; self.last = d
        self.live.update(d["Z"], d["T"], d["t"], d["hist"], d["z_melt"]); self.plot.draw()
        drift = h.get("drift", float("inf"))
        self.info["sweep"].setText(f"sweep: {it + 1}"); self.info["elapsed"].setText(f"elapsed: {time.time() - self.t_start:.0f} s")
        self.info["T₀ now"].setText(f"T₀ now: {h['T0']:.1f} K")
        self.info["change"].setText(f"change: {drift:.2f} K → stop at {self.tol:g} K" if math.isfinite(drift) else "change: –")
        if math.isfinite(drift) and drift > 0:
            if self.d_first is None: self.d_first = max(drift, self.tol * 1.01)
            p = (math.log(self.d_first) - math.log(drift)) / (math.log(self.d_first) - math.log(self.tol))
            self.bar.setValue(int(100 * min(max(p, 0), 1)))
        if it // 100 > self.last_logged // 100 or self.last_logged < 0:
            self.last_logged = it
            self.write(f"sweep {it + 1}: T₀ {h['T0']:.1f} K, x₀ {h['x0']:.3f}, y₀ {h['y0']:.3f}, melting at {h['z_melt']:.2f} m")

    def retheme(self):
        """Redraw the live plots in the current theme."""
        if getattr(self, "start_args", None) is None:
            bp.prep(self.plot.fig); self.plot.draw(); return
        self.live.start(*self.start_args)
        if self.last is not None:
            d = self.last; self.live.update(d["Z"], d["T"], d["t"], d["hist"], d["z_melt"])
        self.plot.draw()

    def done(self, res):
        msg = ("converged" if res["converged"] else ("stopped by user" if res.get("stopped") else "NOT converged (maximum sweeps)"))
        self.title.setText(f"Finished: {msg}"); self.bar.setValue(100 if res["converged"] else self.bar.value())
        self.write(f"{msg} after {len(res['history'])} sweeps ({res['seconds']:.0f} s). T₀ = {res['T'][0]:.1f} K")
        if res.get("hearth"):
            h = res["hearth"]
            self.write(f"hearth: hot metal {h['T_hm']:.0f} K, C {h['C']:.2f} %, Si {h['Si']:.2f} %, Mn {h['Mn']:.2f} %")
        if res.get("method") == "yagi_grid":
            self.write(f"2-D grid: {len(res['rings'])} columns, {'converged' if res['split_converged'] else 'NOT converged'} after "
                       f"{len(res['split_history'])} sweeps ({res['seconds_total']:.0f} s); pressure drop {res['grid']['dp']:.0f} kgf/m², "
                       f"{100 * res['grid']['lateral']:.0f} % of the gas leaves the top in another column")
        elif res.get("dim") == "2D":
            self.write(f"2-D: {len(res['rings'])} rings, gas split {'converged' if res['split_converged'] else 'NOT converged'} "
                       f"after {len(res['split_history'])} splits ({res['seconds_total']:.0f} s)")
        if res.get("outer") is not None:
            s = m.summary(res)
            self.write(f"charge rates {'found' if res.get('outer_converged') else 'NOT found'} after {len(res['outer'])} steps "
                       f"({res.get('seconds_total', 0):.0f} s): pig iron {s['pig iron rate W_p (t/hr)']:.1f} t/hr, "
                       f"carbon ratio {s['carbon ratio C_r (kg C/t pig)']:.0f} kg C/t")
            if not res.get("outer_converged"):
                self.title.setText("Finished: charge rates NOT found (read with care)")


# ============================================================================= RESULT
def plot_2d_or_note(fig, res):
    if res.get("dim") == "2D":
        bp.plot_2d(fig, res)
    else:
        fig.clear(); bp.prep(fig)
        fig.text(0.5, 0.5, "This run is 1-D. Choose Model: 2-D in the top bar and run again to see the radius, the cohesive zone "
                 "shape and the r–z maps.", ha="center", va="center", fontsize=11, wrap=True)


HEADLINE = [("Pig iron rate", "t/hr"), ("Hot metal T", ""), ("Hot metal C / Si / Mn", ""), ("Top gas temperature", ""),
            ("CO utilisation", ""), ("Carbon ratio", ""), ("Ore / coke rate", ""), ("Pressure drop", ""), ("Melting starts", "")]


SIMPLE_HEADLINE = [("Pig iron rate", ""), ("Hot metal T", ""), ("Hot metal C / Si / Mn", ""), ("Top gas temperature", ""),
                   ("CO utilisation", ""), ("Carbon ratio", ""), ("Ore / coke rate", "")]
SIMPLE_PLOTS = ("Temperatures, reduction and gas", "Furnace and streams", "Furnace maps")
SIMPLE_TABS = ("Overview", "Inside the furnace", "2-D", "Design check")


def headline_kpis(k, headline=None):
    """The few numbers shown as cards on the Overview (picked from the full KPI list by their title)."""
    out = []
    for key, _ in (headline or HEADLINE):
        for title, value in k:
            if title.startswith(key):
                out.append((title.split(" (")[0], value)); break
    return out


class KpiCard(QFrame):
    def __init__(self):
        super().__init__(); self.setObjectName("kpicard")
        lay = QVBoxLayout(self); lay.setContentsMargins(12, 8, 12, 8); lay.setSpacing(2)
        self.value = QLabel("–"); self.value.setObjectName("kpiBig"); self.title = QLabel(""); self.title.setObjectName("kpiTitle")
        self.title.setWordWrap(True); lay.addWidget(self.value); lay.addWidget(self.title)

    def set(self, title, value):
        self.title.setText(title); self.value.setText(value); self.setVisible(bool(title))


class PlotSwitcher(QWidget):
    """One plot area with a drop-down to choose the plot (replaces many tabs)."""
    def __init__(self, items, figsize=(13, 5.8), extra=None):
        super().__init__()
        self.items = items                                    # [(name, fn(fig, res), figsize)]
        lay = QVBoxLayout(self); lay.setContentsMargins(0, 8, 0, 0)
        row = QHBoxLayout(); row.addWidget(QLabel("Show"))
        self.box = QComboBox(); self.box.addItems([n for n, _, _ in items]); self.box.setMinimumWidth(260)
        row.addWidget(self.box)
        if extra is not None: row.addWidget(extra)
        row.addStretch(1); lay.addLayout(row)
        self.stack = QStackedWidget(); self.panels = []
        for name, _, size in items:
            p = PlotPanel(figsize=size, panels=not name.startswith("All ")); self.panels.append(p); self.stack.addWidget(p)
        lay.addWidget(self.stack, 1)
        self.map = list(range(len(items)))
        self.box.currentIndexChanged.connect(lambda i: self.stack.setCurrentIndex(self.map[i]) if 0 <= i < len(self.map) else None)

    def set_filter(self, names=None):
        """v7: show only these plots in the drop-down (None = all)."""
        keep = [i for i, (n, _, _) in enumerate(self.items) if names is None or n in names]
        if keep == self.map: return
        self.box.blockSignals(True); self.box.clear(); self.map = keep
        self.box.addItems([self.items[i][0] for i in keep]); self.box.blockSignals(False)
        self.box.setCurrentIndex(0); self.stack.setCurrentIndex(self.map[0])

    def current(self):
        i = self.map[max(self.box.currentIndex(), 0)]; return self.items[i][0], self.items[i][1], self.panels[i]


class ResultPage(QWidget):
    """Results in seven tabs: Overview · Inside the furnace · 2-D · Balances · Hearth & Rist · Design check · Compare."""
    def __init__(self, main):
        super().__init__()
        self.main = main
        lay = QVBoxLayout(self); lay.setContentsMargins(16, 10, 16, 10)
        top = QHBoxLayout(); top.addWidget(QLabel("Run"))
        self.run_box = QComboBox(); self.run_box.setMinimumWidth(380); self.run_box.currentIndexChanged.connect(self.show_run)
        top.addWidget(self.run_box); top.addStretch(1)
        more = QToolButton(); more.setText("Export ▾"); more.setPopupMode(QToolButton.InstantPopup); mm = QMenu(more)
        mm.addAction("Save this plot as PNG…", self.save_png); mm.addAction("Export everything to Excel…", self.export_excel)
        mm.addSeparator(); mm.addAction("Load these inputs into Setup", self.load_inputs)
        more.setMenu(mm); top.addWidget(more)
        lay.addLayout(top)
        self.tabs = QTabWidget(); lay.addWidget(self.tabs, 1)
        self.measured = None; self.measured_name = ""
        # ---- 1. overview: cards + main profiles + all numbers
        ov = QWidget(); ol = QVBoxLayout(ov); ol.setContentsMargins(0, 10, 0, 0)
        grid = QGridLayout(); grid.setSpacing(8); self.cards = []
        for i in range(len(HEADLINE)):
            c = KpiCard(); self.cards.append(c); grid.addWidget(c, i // 5, i % 5)
        ol.addLayout(grid)
        self.design_line = QLabel(""); self.design_line.setWordWrap(True); self.design_line.setTextFormat(Qt.RichText)
        ol.addWidget(self.design_line)
        split = QSplitter(Qt.Horizontal)
        self.summary_plot = PlotPanel(figsize=(10, 4.6)); split.addWidget(self.summary_plot)
        self.kpi_table = QTableWidget(0, 2); self.kpi_table.setHorizontalHeaderLabels(["All results", ""])
        self.kpi_table.verticalHeader().setVisible(False); self.kpi_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.kpi_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch); self.kpi_table.setMinimumWidth(320)
        split.addWidget(self.kpi_table); split.setStretchFactor(0, 3); split.setStretchFactor(1, 1)
        ol.addWidget(split, 1)
        self.tabs.addTab(ov, "Overview")
        # ---- 2. inside the furnace: one plot area, choose the plot
        meas = QToolButton(); meas.setText("Measured data ▾"); meas.setPopupMode(QToolButton.InstantPopup); me = QMenu(meas)
        me.addAction("Load measured data (CSV)…", self.load_measured); me.addAction("Clear measured data", self.clear_measured)
        me.addAction("Save empty CSV template…", self.save_measured_template); meas.setMenu(me)
        self.inside = PlotSwitcher([
            ("Temperatures, reduction and gas", bp.plot_temperatures_gas, (13, 5.6)),
            ("Furnace and streams", lambda fig, res: bp.plot_schematic(fig, res["P_used"], res, res.get("dim", "1D")), (13, 8.6)),
            ("Gas flow and pressure", bp.plot_flow, (13, 5.6)),
            ("Reaction rates", bp.plot_rates, (12, 5.6)),
            ("Burden (phases in the ore)", lambda fig, res: bp.plot_burden(fig, res, self.measured), (13, 6.0)),
            ("Furnace maps", bp.plot_maps, (13, 6.2)),
            ("All profiles in one", bp.plot_all_in_one, (9, 9.5))], extra=meas)
        iw = QWidget(); il = QVBoxLayout(iw); il.setContentsMargins(0, 0, 0, 0); il.addWidget(self.inside, 1)
        self.meas_label = QLabel(""); self.meas_label.setObjectName("hint"); self.meas_label.setWordWrap(True); il.addWidget(self.meas_label)
        self.meas_table = QTableWidget(0, 0); self.meas_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.meas_table.verticalHeader().setVisible(False); self.meas_table.setVisible(False); self.meas_table.setMaximumHeight(180)
        il.addWidget(self.meas_table)
        self.inside.box.currentIndexChanged.connect(lambda _: self.draw_current())
        self.tabs.addTab(iw, "Inside the furnace")
        # ---- 3. 2-D
        tw = QWidget(); tl = QVBoxLayout(tw); tl.setContentsMargins(0, 8, 0, 0); sp2 = QSplitter(Qt.Vertical)
        self.sw2d = PlotSwitcher([("Temperatures, reduction and cohesive zone", plot_2d_or_note, (14, 11)),
                                  ("Gas flow and pressure (Yagi grid)", bp.plot_gas_flow, (15, 10.5)),
                                  ("Mesh, layers and solid flow (Yagi grid)", bp.plot_mesh_structure, (16, 9))])
        self.sw2d.box.currentIndexChanged.connect(lambda _: self.draw_current()); self.plot2d = self.sw2d.panels[0]
        sp2.addWidget(self.sw2d)
        self.ring_table = QTableWidget(0, 0); self.ring_table.verticalHeader().setVisible(False)
        self.ring_table.setEditTriggers(QAbstractItemView.NoEditTriggers); sp2.addWidget(card(self.ring_table, "Rings or grid columns (1 = centre)"))
        sp2.setStretchFactor(0, 4); sp2.setStretchFactor(1, 1); tl.addWidget(sp2)
        self.tabs.addTab(tw, "2-D")
        # ---- 4. balances
        bw = QWidget(); bl = QVBoxLayout(bw); bl.setContentsMargins(0, 8, 0, 0); sp = QSplitter(Qt.Vertical)
        self.bal_plot = PlotPanel(figsize=(14, 12)); sp.addWidget(self.bal_plot)
        low = QWidget(); ll = QHBoxLayout(low); ll.setContentsMargins(0, 0, 0, 0)
        self.bal_table = QTableWidget(0, 6)
        self.bal_table.setHorizontalHeaderLabels(["Balance", "In / out", "Stream", "Value", "Unit", "% of input"])
        self.bal_table.verticalHeader().setVisible(False); self.bal_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.bal_table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self.check_table = QTableWidget(0, 2); self.check_table.setHorizontalHeaderLabels(["Model checks", "Value"])
        self.check_table.verticalHeader().setVisible(False); self.check_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.check_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        ll.addWidget(card(self.bal_table, "Whole furnace (C, Fe, O, energy)"), 3); ll.addWidget(card(self.check_table, "Model checks"), 2)
        sp.addWidget(low); sp.setStretchFactor(0, 3); sp.setStretchFactor(1, 2); bl.addWidget(sp)
        self.tabs.addTab(bw, "Balances")
        # ---- 5. hearth and Rist
        hw = QWidget(); hl = QHBoxLayout(hw); hl.setContentsMargins(0, 8, 0, 0)
        self.hearth_table = QTableWidget(0, 2); self.hearth_table.setHorizontalHeaderLabels(["Hearth", "Value"])
        self.hearth_table.verticalHeader().setVisible(False); self.hearth_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.hearth_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch); self.hearth_table.setMaximumWidth(460)
        hl.addWidget(card(self.hearth_table, "Hearth (liquid pool)"))
        self.rist_plot = PlotPanel(figsize=(14, 7)); hl.addWidget(self.rist_plot, 1)
        self.tabs.addTab(hw, "Hearth && Rist")
        # ---- 6. design check (v6)
        dw = QWidget(); dl = QVBoxLayout(dw); dl.setContentsMargins(0, 8, 0, 0); spd = QSplitter(Qt.Vertical)
        self.design_table = QTableWidget(0, 5)
        self.design_table.setHorizontalHeaderLabels(["Group", "Check", "Value", "Reference", "Status"])
        self.design_table.verticalHeader().setVisible(False); self.design_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.design_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        spd.addWidget(card(self.design_table, "Design check (hover a row for the source of the limit)"))
        self.design_plot = PlotPanel(figsize=(13, 4.6)); spd.addWidget(self.design_plot)
        spd.setStretchFactor(0, 3); spd.setStretchFactor(1, 2); dl.addWidget(spd)
        self.tabs.addTab(dw, "Design check")
        # ---- 7. compare
        cmpw = QWidget(); cl = QHBoxLayout(cmpw); cl.setContentsMargins(0, 8, 0, 0)
        self.cmp_list = QListWidget(); self.cmp_list.setMaximumWidth(320); self.cmp_list.itemChanged.connect(self.draw_compare)
        side = QWidget(); sdl = QVBoxLayout(side); sdl.setContentsMargins(0, 0, 0, 0)
        sdl.addWidget(QLabel("Tick the runs to compare:")); sdl.addWidget(self.cmp_list, 1)
        self.cmp_plant = QCheckBox("show the plant / paper values"); self.cmp_plant.setChecked(True)
        self.cmp_plant.toggled.connect(self.draw_compare); sdl.addWidget(self.cmp_plant)
        right = QWidget(); rl = QVBoxLayout(right); rl.setContentsMargins(0, 0, 0, 0)
        self.cmp_table = QTableWidget(0, 0); self.cmp_table.setEditTriggers(QAbstractItemView.NoEditTriggers); self.cmp_table.setMaximumHeight(320)
        self.cmp_plot = PlotPanel(figsize=(12, 5.6)); rl.addWidget(self.cmp_table); rl.addWidget(self.cmp_plot, 1)
        cl.addWidget(side); cl.addWidget(right, 1)
        self.tabs.addTab(cmpw, "Compare")
        self.tabs.currentChanged.connect(lambda _: self.draw_current())
        self.drawn = set(); self.simple = False; self.is2d = False

    # ---------- v7: simple / expert view
    def set_simple(self, on):
        self.simple = bool(on)
        self.inside.set_filter(SIMPLE_PLOTS if self.simple else None)
        self.kpi_table.setVisible(not self.simple)
        self.apply_tabs()
        if self.current() is not None: self.show_run()

    def apply_tabs(self):
        for i in range(self.tabs.count()):
            name = self.tabs.tabText(i)
            vis = (name in SIMPLE_TABS or not self.simple) and (name != "2-D" or self.is2d)
            set_tab_visible(self.tabs, i, vis)

    # ---------- measured burden data
    def load_measured(self):
        path, _ = QFileDialog.getOpenFileName(self, "Load measured data", "", "CSV file (*.csv);;All files (*)")
        if not path: return
        try:
            self.measured = m.read_measured(path); self.measured_name = os.path.basename(path)
        except Exception as e:
            QMessageBox.warning(self, APP_NAME, f"Could not read the file:\n{e}"); return
        self.refresh_measured()

    def clear_measured(self):
        self.measured = None; self.measured_name = ""; self.refresh_measured()

    def save_measured_template(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save CSV template", "measured_burden.csv", "CSV file (*.csv)")
        if not path: return
        with open(path, "w", encoding="utf-8") as f:
            f.write("# " + m.MEASURED_HELP + "\n# Leave a cell empty if it was not measured. Delete these # lines if you like.\n"
                    "z,fs,Fe2O3,Fe3O4,FeO,Fe,t_solid,t_gas,CO,CO2\n")

    def refresh_measured(self):
        run = self.current()
        if self.measured is None:
            self.meas_label.setText(""); self.meas_table.setVisible(False)
        else:
            self.meas_label.setText(f"Measured data: {self.measured_name} ({len(self.measured)} points) — shown on the Burden plot.")
            if run is not None:
                df = m.compare_measured(run[2], self.measured)
                self.meas_table.setColumnCount(len(df.columns)); self.meas_table.setRowCount(len(df))
                self.meas_table.setHorizontalHeaderLabels(list(df.columns))
                for i, r in enumerate(df.itertuples(index=False)):
                    for j, v in enumerate(r):
                        it = QTableWidgetItem(f"{v:.4g}" if isinstance(v, (float, np.floating)) else str(v))
                        if j > 1: it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                        self.meas_table.setItem(i, j, it)
                self.meas_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
                self.meas_table.setVisible(len(df) > 0)
        self.drawn = {d for d in self.drawn if not d.startswith("inside:Burden")}; self.draw_current()

    # ---------- runs
    def add_run(self, label):
        self.run_box.blockSignals(True); self.run_box.addItem(label); self.run_box.blockSignals(False)
        it = QListWidgetItem(label); it.setFlags(it.flags() | Qt.ItemIsUserCheckable); it.setCheckState(Qt.Checked)
        self.cmp_list.blockSignals(True); self.cmp_list.addItem(it); self.cmp_list.blockSignals(False)
        self.run_box.setCurrentIndex(self.run_box.count() - 1); self.show_run()

    def current(self):
        i = self.run_box.currentIndex()
        return self.main.runs[i] if 0 <= i < len(self.main.runs) else None

    @staticmethod
    def _fill(table, rows, align_right=(1,), bold_rows=()):
        table.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, c in enumerate(row):
                it = QTableWidgetItem(str(c))
                if j in align_right: it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if i in bold_rows:
                    f = it.font(); f.setBold(True); it.setFont(f)
                table.setItem(i, j, it)

    def show_run(self, *_):
        run = self.current()
        if run is None: return
        label, case, res = run
        is2d = res.get("dim") == "2D"
        k = bf2d.kpis(res) if is2d else bc.kpis(res)
        for c, (t, v) in zip(self.cards, headline_kpis(k, SIMPLE_HEADLINE if self.simple else None) + [("", "")] * len(self.cards)):
            c.set(t, v)
        self._fill(self.kpi_table, k)
        bp.plot_summary(self.summary_plot.fig, res); self.summary_plot.draw()
        self.is2d = is2d; self.apply_tabs()
        rows = bh.hearth_table(res["hearth"]) if res.get("hearth") else [("Hearth model", "off (pig iron inputs used)")]
        self._fill(self.hearth_table, rows)
        try:
            brows = bfbalance.balance_rows(res)
        except Exception as e:
            brows = [("error", "", str(e), float("nan"), "", float("nan"))]
        cells, bold = [], []
        for i, (bal, d, name, v, unit, pct) in enumerate(brows):
            cells.append([bal, d, name, "" if v != v else (f"{v:+.2f}" if d == "closure" else f"{v:.2f}"), unit,
                          "" if pct != pct else f"{pct:.1f}"])
            if d in ("total in", "total out", "closure"): bold.append(i)
        self._fill(self.bal_table, cells, align_right=(3, 5), bold_rows=bold)
        try:
            chk = bfbalance.model_checks(res)
        except Exception as e:
            chk = [("error", str(e))]
        self._fill(self.check_table, chk)
        try:
            import bfdesign
            drows = bfdesign.checks(res)
        except Exception as e:
            drows = [("error", str(e), "", "", "warning", "")]
        n_ok = sum(1 for r in drows if r[4] == "ok"); bad = [r for r in drows if r[4] in ("caution", "warning")]
        line = f"<b>Design check:</b> <span style='color:#2E7D32'>● {n_ok} ok</span>"
        if bad:
            line += f" · <span style='color:#B26A00'>● {len(bad)} to look at</span> ({', '.join(r[1] for r in bad)})"
        self.design_line.setText(line + " — details on the Design check tab.")
        if self.simple: drows = [r for r in drows if r[4] != "info"]
        self.design_table.setRowCount(len(drows))
        colours = {"ok": "#2E7D32", "caution": "#B26A00", "warning": "#C62828", "info": None}
        words = {"ok": "● ok", "caution": "● caution", "warning": "● check", "info": ""}
        for i, (grp, item, val, ref, st, src) in enumerate(drows):
            for j, txt in enumerate([grp, item, val, ref, words.get(st, st)]):
                it = QTableWidgetItem(str(txt))
                if src: it.setToolTip(str(src))
                if j == 4 and colours.get(st): it.setForeground(QBrush(QColor(colours[st])))
                self.design_table.setItem(i, j, it)
        rt = bf2d.ring_table(res) if is2d else []
        cols = list(rt[0].keys()) if rt else ["1-D run: no rings"]
        self.ring_table.setColumnCount(len(cols)); self.ring_table.setRowCount(len(rt)); self.ring_table.setHorizontalHeaderLabels(cols)
        for i, row in enumerate(rt):
            for j, c in enumerate(cols):
                v = row[c]; it = QTableWidgetItem(f"{v:.0f}" if c == "ring" else f"{v:.3g}" if abs(v) < 100 else f"{v:.0f}")
                it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter); self.ring_table.setItem(i, j, it)
        self.drawn = set()
        self.draw_current(); self.draw_compare()
        if self.measured is not None: self.refresh_measured()

    def _target(self):
        """(key, fn, panel) of the plot on the visible tab, or None."""
        i = self.tabs.currentIndex(); name = self.tabs.tabText(i)
        if name == "Overview": return "overview", bp.plot_summary, self.summary_plot
        if name == "Inside the furnace":
            n, fn, p = self.inside.current(); return "inside:" + n, fn, p
        if name == "2-D":
            n, fn, p = self.sw2d.current(); return "2d:" + n, fn, p
        if name == "Balances": return "balance", bp.plot_balance, self.bal_plot
        if name.startswith("Hearth"): return "rist", lambda fig, res: __import__("bfrist").plot_rist(fig, res), self.rist_plot
        if name == "Design check": return "design", bp.plot_design, self.design_plot
        if name == "Compare": return "compare", lambda fig, res: bp.plot_compare(fig, self.compare_runs()), self.cmp_plot
        return None

    def draw_current(self):
        run = self.current(); t = self._target()
        if run is None or t is None: return
        key, fn, p = t
        if key not in self.drawn:
            try:
                p.show(fn, run[2]); self.drawn.add(key); return
            except Exception as e:
                p._fn = None
                p.fig.clear(); p.fig.text(0.5, 0.5, f"This plot is not available for this run:\n{e}", ha="center", va="center")
            p.draw(); self.drawn.add(key)

    def compare_runs(self):
        runs = [self.main.runs[i][::2] for i in range(self.cmp_list.count())
                if self.cmp_list.item(i).checkState() == Qt.Checked and i < len(self.main.runs)]
        return [(lab.split(" · ")[0] + " · " + lab.split(" · ")[1], res) for lab, res in runs]

    def draw_compare(self, *_):
        runs = self.compare_runs()
        bp.plot_compare(self.cmp_plot.fig, runs)
        self.cmp_plot.draw(); self.drawn.add("compare")
        self.cmp_table.clear()
        cols = []
        if self.cmp_plant.isChecked() and runs:
            cols.append(("Plant / paper", bc.plant_kpis(runs[0][1]["P_used"])))
        cols += [(lab.split(" · ")[0], bc.compare_kpis(r)) for lab, r in runs]
        if not cols: return
        rows = [kk for kk, _ in bc.compare_kpis(runs[0][1])] if runs else [kk for kk, _ in cols[0][1]]
        self.cmp_table.setRowCount(len(rows)); self.cmp_table.setColumnCount(len(cols))
        self.cmp_table.setVerticalHeaderLabels(rows); self.cmp_table.setHorizontalHeaderLabels([c for c, _ in cols])
        for j, (_, vals) in enumerate(cols):
            d = dict(vals)
            for i, r in enumerate(rows):
                self.cmp_table.setItem(i, j, QTableWidgetItem(d.get(r, "–")))

    def current_figure(self):
        t = self._target(); return t[2].fig if t else None

    def save_png(self):
        t = self._target(); run = self.current()
        if t is None or run is None:
            QMessageBox.information(self, APP_NAME, "Choose a tab with a plot first."); return
        key, fn, p = t
        path, _ = QFileDialog.getSaveFileName(self, "Save plot", f"{key.replace('inside:', '').replace(' ', '_')}.png", "PNG image (*.png)")
        if not path: return
        with bp.theme(False):                        # plots for reports are always saved light
            f = Figure(figsize=p.fig.get_size_inches()); fn(f, run[2]); f.savefig(path, dpi=200, bbox_inches="tight")

    def redraw_all(self):
        """Draw everything again (after a theme change)."""
        if self.current() is not None:
            self.show_run()

    def export_excel(self):
        run = self.current()
        if run is None: return
        path, _ = QFileDialog.getSaveFileName(self, "Export to Excel", f"{run[1]['name']}.xlsx", "Excel workbook (*.xlsx)")
        if not path: return
        try:
            bc.export_excel(path, run[1], run[2]); QMessageBox.information(self, APP_NAME, f"Saved:\n{path}")
        except Exception as e:
            QMessageBox.warning(self, APP_NAME, f"Could not save the Excel file:\n{e}")

    def load_inputs(self):
        run = self.current()
        if run is not None:
            self.main.set_case(copy.deepcopy(run[1])); self.main.go(0)


# ============================================================================= main window
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP_NAME); self.resize(1400, 880)
        self.case = bc.preset_case("A"); self.loading = False; self.runs = []; self.thread = None; self.worker = None
        central = QWidget(); central.setObjectName("page"); self.setCentralWidget(central)
        root = QVBoxLayout(central); root.setContentsMargins(0, 0, 0, 0); root.setSpacing(0)
        # ---- top bar
        bar = QFrame(); bar.setObjectName("topbar"); bl = QHBoxLayout(bar); bl.setContentsMargins(14, 7, 14, 7); bl.setSpacing(8)
        t = QLabel(APP_NAME); t.setObjectName("title"); bl.addWidget(t)
        sub = QLabel(f"v{bc.APP_VERSION} · Muchi (1967) · Yagi & Muchi (1970)"); sub.setObjectName("subtitle"); bl.addWidget(sub); bl.addStretch(1)
        self.case_lab = QLabel("Case"); bl.addWidget(self.case_lab); self.name = QLineEdit(); self.name.setFixedWidth(240)
        self.name.textEdited.connect(lambda s: self.case.__setitem__("name", s)); bl.addWidget(self.name)
        pre = QToolButton(); pre.setText("Preset"); pre.setPopupMode(QToolButton.InstantPopup); menu = QMenu(pre)
        menu.addAction("B.F. (A) — 1967 plant data (current mode and model)", lambda: self.load_preset("A"))
        menu.addAction("B.F. (D) — 1967 plant data (current mode and model)", lambda: self.load_preset("D"))
        menu.addAction("B.F. (A) — 1970b standard case (Estimate, 1970b, top 2.033 kgf/cm²)", self.load_standard_1970b)
        pre.setMenu(menu); bl.addWidget(pre); self.preset_btn = pre
        for text, fn in [("Open…", self.open_case), ("Save…", self.save_case)]:
            b = QPushButton(text); b.clicked.connect(fn); bl.addWidget(b)
        bl.addSpacing(10)
        self.expert_box = QCheckBox("Expert view")
        self.expert_box.setToolTip("Off: the simple view (furnace, charge, blast; key results).\n"
                                   "On: every input and every result (shape, burden, charging, model, solver, balances, hearth, compare).")
        bl.addWidget(self.expert_box)
        root.addWidget(bar)
        body = QHBoxLayout(); body.setContentsMargins(0, 0, 0, 0); body.setSpacing(0); root.addLayout(body, 1)
        # ---- left navigation
        nav = QFrame(); nav.setObjectName("nav"); nav.setFixedWidth(220); nl = QVBoxLayout(nav); nl.setContentsMargins(0, 12, 0, 12); nl.setSpacing(2)
        self.nav_group = QButtonGroup(self); self.nav_buttons = []
        for i, name in enumerate(["Setup", "Progress", "Result"]):
            b = QPushButton(name); b.setObjectName("navbtn"); b.setCheckable(True); self.nav_group.addButton(b, i)
            b.clicked.connect(lambda _, k=i: self.go(k)); nl.addWidget(b); self.nav_buttons.append(b)
        nl.addSpacing(14)
        rs = QVBoxLayout(); rs.setContentsMargins(12, 0, 12, 0); rs.setSpacing(3); nl.addLayout(rs)
        def head(text):
            lab = QLabel(text); lab.setObjectName("navhead"); rs.addSpacing(6); rs.addWidget(lab); return lab
        head("MODEL"); self.dim_box = QComboBox(); self.dim_box.addItems(list(bc.DIM_LABELS.values()))
        self.dim_box.setToolTip("1-D: one column (values change only with height).\n2-D rings: rings from the centre to the wall, each a "
                                "full 1-D column; the blast is shared so that all rings have the same pressure drop.\n2-D grid, Yagi "
                                "1982: one r–z grid of equal-width columns; pressure and gas (temperature, CO, CO2, H2) are solved on "
                                "the whole grid, so gas can flow sideways; solids move straight down. Kinetics as chosen below.")
        self.dim_box.currentIndexChanged.connect(self.dim_changed); rs.addWidget(self.dim_box)
        head("MODE"); self.mode_box = QComboBox(); self.mode_box.addItems(list(bc.MODE_LABELS.values()))
        self.mode_box.setToolTip("\n\n".join(f"{bc.MODE_LABELS[k]}: {bc.MODE_HELP[k]}" for k in m.MODES))
        self.mode_box.currentIndexChanged.connect(self.mode_changed); rs.addWidget(self.mode_box)
        self.chem_head = head("CHEMISTRY"); self.model_box = QComboBox(); self.model_box.addItems(list(bc.MODEL_LABELS.values()))
        self.model_box.setToolTip("\n\n".join(f"{bc.MODEL_LABELS[k]}: {bc.MODEL_HELP[k]}" for k in m.MODELS))
        self.model_box.currentIndexChanged.connect(self.model_changed); rs.addWidget(self.model_box)
        self.kin_head = head("SOLUTION LOSS"); self.kin_box = QComboBox(); self.kin_box.addItems(list(bc.KINETICS)); self.kin_box.setToolTip(bc.KINETICS_HELP)
        self.kin_box.currentIndexChanged.connect(self.kinetics_changed); rs.addWidget(self.kin_box)
        for b_ in (self.dim_box, self.mode_box, self.model_box, self.kin_box):
            b_.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon); b_.setMinimumContentsLength(12)
        nl.addStretch(1)
        btns = QVBoxLayout(); btns.setContentsMargins(12, 0, 12, 0); btns.setSpacing(6); nl.addLayout(btns)
        chk = QPushButton("Check inputs"); chk.clicked.connect(self.check_boundaries); btns.addWidget(chk); self.check_btn = chk
        self.run_btn = QPushButton("Run"); self.run_btn.setObjectName("run"); self.run_btn.clicked.connect(self.run_or_stop)
        btns.addWidget(self.run_btn)
        th = QHBoxLayout(); tl_ = QLabel("Theme"); tl_.setObjectName("hint"); th.addWidget(tl_)
        self.theme_box = QComboBox(); self.theme_box.addItems(["System", "Light", "Dark"]); th.addWidget(self.theme_box, 1)
        btns.addSpacing(6); btns.addLayout(th)
        self.status = QLabel("Inputs valid"); self.status.setObjectName("hint")
        sb = QStatusBar(); sb.addWidget(self.status, 1); sb.setSizeGripEnabled(False); self.setStatusBar(sb)
        body.addWidget(nav)
        # ---- pages
        self.stack = QStackedWidget()
        self.setup = SetupPage(self); self.progress = ProgressPage(); self.result = ResultPage(self)
        for w in (self.setup, self.progress, self.result): self.stack.addWidget(w)
        body.addWidget(self.stack, 1)
        self.set_case(self.case); self.go(0)
        self.settings = QSettings("BlastFurnaceModel", "BlastFurnaceModel")
        self.theme_box.setCurrentText(str(self.settings.value("theme", "System")))
        self.theme_box.currentTextChanged.connect(self.theme_changed)
        self.expert_box.setChecked(str(self.settings.value("expert", "false")).lower() == "true")
        self.expert_box.toggled.connect(self.view_changed); self.view_changed(self.expert_box.isChecked(), save=False)
        try:
            QApplication.styleHints().colorSchemeChanged.connect(lambda *_: self.apply_theme())
        except Exception:
            pass
        self.apply_theme()

    # ---------- v7: simple / expert view
    def view_changed(self, expert, save=True):
        simple = not expert
        if save: self.settings.setValue("expert", "true" if expert else "false")
        for w_ in (self.chem_head, self.model_box, self.kin_head, self.kin_box, self.check_btn, self.preset_btn, self.case_lab, self.name):
            w_.setVisible(expert)
        self.setup.set_simple(simple); self.result.set_simple(simple)

    # ---------- theme
    def theme_changed(self, mode):
        self.settings.setValue("theme", mode); self.apply_theme()

    def apply_theme(self):
        mode = self.theme_box.currentText()
        dark = system_is_dark() if mode == "System" else (mode == "Dark")
        p = DARK if dark else LIGHT
        app = QApplication.instance(); app.setPalette(make_palette(p)); app.setStyleSheet(make_style(p))
        bp.set_theme(dark); self.dark = dark
        self.setup.dimension.update_preview(); self.result.redraw_all(); self.progress.retheme()
        self.setup.raw.select(self.setup.raw.current)

    # ---------- navigation and case
    def go(self, i):
        self.stack.setCurrentIndex(i); self.nav_buttons[i].setChecked(True)

    def set_case(self, case):
        self.loading = True
        try:
            self.case = case; self.name.setText(case["name"]); self.setup.refresh()
            self.mode_box.setCurrentIndex(m.MODES.index(case.get("mode", "analyse")))
            self.dim_box.setCurrentIndex(list(bc.DIM_LABELS).index(case.get("dim", "1D")))
            self.model_box.setCurrentIndex(m.MODELS.index(case["inputs"].get("model", "1967")))
            self.kin_box.setCurrentIndex(list(bc.KINETICS.values()).index(case["inputs"].get("kinetics", "paper")))
        finally:
            self.loading = False
        self.inputs_changed()

    def inputs_changed(self):
        """Called after every change of an input: check the inputs and update the furnace drawing."""
        if not hasattr(self, "status"):
            return
        try:
            probs = bc.validate(self.case)
        except Exception as e:
            probs = [("error", str(e))]
        errs = [p for l, p in probs if l == "error"]; warns = [p for l, p in probs if l != "error"]
        self.status.setText(("Inputs: " + errs[0]) if errs else (f"Inputs valid ({len(warns)} warning(s))" if warns else "Inputs valid"))
        if hasattr(self, "setup") and self.setup.tabs.currentWidget() is self.setup.overview:
            self.setup.overview.refresh()

    def dim_changed(self, i):
        if self.loading: return
        self.case["dim"] = list(bc.DIM_LABELS)[i]
        self.status.setText({"2D": "2-D rings: each ring is solved as a column; a run takes about n × the 1-D time per gas split.",
                             "2DY": "2-D grid (Yagi 1982): gas solved on the r–z grid, solids straight down in each column."}
                            .get(self.case["dim"], "1-D model."))
        self.setup.quick.refresh(); self.inputs_changed()

    def model_changed(self, i):
        if self.loading: return
        model = m.MODELS[i]; bc.set_model(self.case["inputs"], model)
        self.loading = True
        try:
            self.setup.model.refresh()
        finally:
            self.loading = False
        self.inputs_changed()
        self.status.setText(f"Model {bc.MODEL_LABELS[model]}: physics switches set on the Model & Solver tab; all other inputs kept.")

    def calibrate_hearth(self):
        if self.worker is not None:
            QMessageBox.information(self, APP_NAME, "Wait until the run has finished."); return
        if QMessageBox.question(self, APP_NAME, "Calibrate the hearth constants on this case (1-D, Analyse)?\n"
                                "Targets: hot metal temperature, Si and Mn of the pig iron inputs. This takes a few minutes.") != QMessageBox.Yes:
            return
        P = bc.params_from_case(self.case); P["heat_method"] = "coupled"
        self.progress.title.setText("Calibrating the hearth …"); self.progress.write("hearth calibration started"); self.go(1)
        self.thread = QThread(self); self.worker = CalibrationWorker(P, self.case["solver"]); self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run); self.worker.progress.connect(self.progress.write)
        self.worker.finished.connect(self.calibration_done); self.worker.failed.connect(self.run_failed)
        self.worker.finished.connect(self.thread.quit); self.worker.failed.connect(self.thread.quit)
        self.thread.finished.connect(self.cleanup_thread); self.set_running(True); self.thread.start()

    def calibration_done(self, out):
        consts, res = out
        self.case["inputs"].update(consts); self.case["inputs"]["heat_method"] = "coupled"
        self.progress.write("hearth constants set: " + ", ".join(f"{k} = {v:.4g}" for k, v in consts.items()))
        self.progress.title.setText("Hearth calibrated"); self.setup.model.refresh()
        self.run_case = copy.deepcopy(self.case); self.run_finished(res)

    def kinetics_changed(self, i):
        if self.loading: return
        self.case["inputs"]["kinetics"] = list(bc.KINETICS.values())[i]; self.inputs_changed()
        self.status.setText("Solution loss: " + list(bc.KINETICS)[i])

    def mode_changed(self, i):
        if self.loading: return
        self.case["mode"] = m.MODES[i]
        self.loading = True
        try:
            self.setup.model.refresh()
        finally:
            self.loading = False
        self.setup.quick.refresh()
        self.status.setText(f"Mode {bc.MODE_LABELS[self.case['mode']]}"
                            + (": the charge rates will be found (about 1–5 min per run)." if self.case["mode"] == "estimate" else "."))

    def load_standard_1970b(self):
        if QMessageBox.question(self, APP_NAME, "Load the standard case of Yagi & Muchi (1970b) for B.F. (A)?\n"
                                "(Estimate mode, model 1970b, top pressure 2.033 kgf/cm² absolute)") == QMessageBox.Yes:
            case = bc.preset_case("A", "1970b", "estimate"); case["inputs"]["P0"] = m.PAPER_STANDARD_P0
            case["name"] = "B.F. (A) 1970b standard"; self.set_case(case)

    def load_preset(self, f):
        model = m.MODELS[self.model_box.currentIndex()]; mode = m.MODES[self.mode_box.currentIndex()]
        if QMessageBox.question(self, APP_NAME, f"Load B.F. ({f}) from the 1967 paper? All inputs are replaced.") == QMessageBox.Yes:
            dim = self.case.get("dim", "1D"); case = bc.preset_case(f, model, mode); case["dim"] = dim
            self.set_case(case)
        else:
            self.setup.quick.refresh()

    def open_case(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open case", "", "Blast furnace case (*.bfcase.json *.json)")
        if not path: return
        try:
            self.set_case(bc.load_case(path))
        except Exception as e:
            QMessageBox.warning(self, APP_NAME, f"Could not open the file:\n{e}")

    def save_case(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save case", f"{self.case['name']}.bfcase.json", "Blast furnace case (*.bfcase.json)")
        if path:
            bc.save_case(path, self.case)

    def check_boundaries(self):
        probs = bc.validate(self.case)
        html = "<h3>Input check</h3>"
        html += "<p style='color:#1F5A2A'>No problems found.</p>" if not probs else "<ul>" + "".join(
            f"<li style='color:{'#B42318' if l == 'error' else '#8A4B00'}'><b>{'Error' if l == 'error' else 'Warning'}:</b> {p}</li>"
            for l, p in probs) + "</ul>"
        if not any(l == "error" for l, _ in probs):
            try:
                df = bc.boundary_check(self.case)
                html += "<h3>Boundary conditions (calculated in &lt; 1 s, before the run)</h3><table cellpadding='4'>"
                html += "".join(f"<tr><td>{r.quantity}</td><td align='right'><b>{r.value:.4g}</b></td><td>{r.unit}</td></tr>" for r in df.itertuples())
                html += "</table>"
            except Exception as e:
                html += f"<p style='color:#B42318'>The boundary conditions could not be calculated: {e}</p>"
        dlg = QDialog(self); dlg.setWindowTitle("Check boundaries"); dlg.resize(620, 560); lay = QVBoxLayout(dlg)
        tb = QTextBrowser(); tb.setHtml(html); lay.addWidget(tb)
        bb = QDialogButtonBox(QDialogButtonBox.Close); bb.rejected.connect(dlg.reject); lay.addWidget(bb); (getattr(dlg, "exec", None) or dlg.exec_)()

    # ---------- running
    def run_or_stop(self):
        if self.worker is not None:
            self.worker.stop(); self.run_btn.setText("Stopping…"); self.run_btn.setEnabled(False); return
        errs = [p for l, p in bc.validate(self.case) if l == "error"]
        if errs:
            QMessageBox.warning(self, APP_NAME, "Please fix these inputs first:\n\n• " + "\n• ".join(errs)); return
        try:
            P = bc.params_from_case(self.case)
        except Exception as e:
            QMessageBox.warning(self, APP_NAME, f"The inputs could not be prepared:\n{e}"); return
        solver = dict(self.case["solver"])
        init = self.runs[-1][2] if (solver.get("warm_start", True) and self.runs) else None
        mode = self.case.get("mode", "analyse"); dim = self.case.get("dim", "1D")
        if dim in ("2D", "2DY") and mode == "estimate":
            self.status.setText("2-D Estimate: the charge is found with the 1-D model + hearth first, then the rings are solved.")
        self.run_case = copy.deepcopy(self.case)
        self.progress.start(self.case["name"], P, solver, init is not None, mode); self.go(1)
        if dim == "2D":
            self.progress.write(f"2-D ring model: {int(P.get('n_rings', 4))} rings, ore/coke profile '{P.get('oc_profile', 'uniform')}'")
        if dim == "2DY":
            self.progress.write(f"v9 three steps: 1-D + hearth → 2-D rings ({int(P.get('yagi_start_rings', 8))}) → 2-D Yagi grid "
                                f"({int(P.get('n_cols', 32))} columns × {int(P.get('grid_rows') or solver['n_grid'])} rows), "
                                f"ore/coke profile '{P.get('oc_profile', 'uniform')}'")
        self.thread = QThread(self); self.worker = SolverWorker(P, init, solver, mode, dim); self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run)
        self.worker.progress.connect(self.progress.update)
        self.worker.finished.connect(self.run_finished); self.worker.failed.connect(self.run_failed)
        self.worker.finished.connect(self.thread.quit); self.worker.failed.connect(self.thread.quit)
        self.thread.finished.connect(self.cleanup_thread)
        self.set_running(True); self.thread.start()

    def set_running(self, on):
        self.run_btn.setText("Stop" if on else "Run"); self.run_btn.setEnabled(True)
        self.run_btn.setProperty("running", "true" if on else "false")
        self.run_btn.style().unpolish(self.run_btn); self.run_btn.style().polish(self.run_btn)
        self.setup.setEnabled(not on)

    def cleanup_thread(self):
        if self.worker is not None: self.worker.deleteLater()
        if self.thread is not None: self.thread.deleteLater()
        self.worker = None; self.thread = None; self.set_running(False)

    def run_finished(self, res):
        self.progress.done(res)
        st = res.get("steps")
        if st:                                               # v9: the 1-D and ring steps are kept as runs too (same inputs)
            for tag, r_ in (("1-D step", st.get("1D")), (f"2-D rings step, {len(st['rings']['rings'])} rings", st.get("rings"))):
                if r_ is None: continue
                lab = (f"{len(self.runs) + 1} · {self.run_case['name']} [{r_['P_used'].get('model', '1967')}, {res.get('mode', 'analyse')}, "
                       f"{tag}] · {datetime.now():%H:%M}")
                self.runs.append((lab, self.run_case, r_)); self.result.add_run(lab)
        label = (f"{len(self.runs) + 1} · {self.run_case['name']} [{res['P_used'].get('model', '1967')}, {res.get('mode', 'analyse')}, "
                 f"{('2-D Yagi grid' if res.get('method') == 'yagi_grid' else '2-D') if res.get('dim') == '2D' else '1-D'}]"
                 f" · {datetime.now():%H:%M}")
        if not res["converged"]: label += " (not converged)"
        self.runs.append((label, self.run_case, res)); self.result.add_run(label); self.go(2)
        self.setup.overview.refresh()

    def run_failed(self, text):
        self.progress.write("ERROR: the run failed."); self.progress.title.setText("Run failed")
        QMessageBox.critical(self, APP_NAME, "The model run failed. Details:\n\n" + text[-1500:])

    def closeEvent(self, ev):
        if self.worker is not None:
            if QMessageBox.question(self, APP_NAME, "A run is still going. Stop it and close?") != QMessageBox.Yes:
                ev.ignore(); return
            self.worker.stop(); self.thread.quit(); self.thread.wait(5000)
        ev.accept()


def selftest():
    """Used by the GitHub build: open the real window off-screen, solve furnace A briefly, draw every tab, export Excel.
    Exit code 0 = everything works inside the packed program. Output goes to selftest.log in the current folder."""
    import tempfile
    log = open(os.path.join(os.getcwd(), "selftest.log"), "w", encoding="utf-8"); sys.stdout = sys.stderr = log
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    bp.setup_style()
    app = QApplication(sys.argv); app.setStyle("Fusion")
    w = MainWindow(); w.show(); app.processEvents()
    out = []
    try:
        w.expert_box.setChecked(True); app.processEvents()           # v7: test every tab in the expert view first
        for mode in ("Dark", "Light"):
            w.theme_box.setCurrentText(mode); app.processEvents()
        w.case["solver"]["max_iter"] = 40; w.case["solver"]["warm_start"] = False
        P = bc.params_from_case(w.case)
        w.progress.start("selftest", P, w.case["solver"], False)
        res = m.solve_furnace(P, max_iter=40, verbose=False, callback=lambda it, Z, prof, row: (w.progress.update(
            dict(it=it, Z=Z, T=prof["T"], t=prof["t"], hist=[row], z_melt=row["z_melt"])) or True))
        w.run_case = copy.deepcopy(w.case); w.run_finished(res); app.processEvents()
        for i in range(w.result.tabs.count()):
            w.result.tabs.setCurrentIndex(i); app.processEvents()
        for i in range(w.setup.tabs.count()):
            w.setup.tabs.setCurrentIndex(i); app.processEvents()
        d = tempfile.mkdtemp(); bc.export_excel(os.path.join(d, "t.xlsx"), w.case, res)
        out.append(f"T0 after 40 sweeps = {res['T'][0]:.1f} K; tabs drawn: {sorted(w.result.drawn)}")
        for model, mode in [("1970a", "analyse"), ("1970b", "estimate"), ("1967", "estimate")]:   # paths, plots, export
            w.model_box.setCurrentIndex(m.MODELS.index(model)); w.mode_box.setCurrentIndex(m.MODES.index(mode)); app.processEvents()
            Pv = bc.params_from_case(w.case)
            rv = m.solve(Pv, mode, max_iter=40, verbose=False, **(dict(max_outer=2) if mode == "estimate" else {}))
            w.run_case = copy.deepcopy(w.case); w.run_finished(rv); app.processEvents()
            for i in range(w.result.tabs.count()):
                w.result.tabs.setCurrentIndex(i); app.processEvents()
            bc.export_excel(os.path.join(d, f"t_{model}_{mode}.xlsx"), w.case, rv)
            out.append(f"{model}/{mode}: T0 after 40 sweeps = {rv['T'][0]:.1f} K")
        # Rist heat balance method, short run
        w.case["inputs"]["heat_method"] = "rist"
        rr = bh.solve_1d_with_hearth(bc.params_from_case(w.case), max_iter=40, max_outer=2, verbose=False)
        w.run_case = copy.deepcopy(w.case); w.run_finished(rr); app.processEvents()
        out.append(f"Rist method: hot metal {rr['hearth']['T_hm']:.0f} K"); w.case["inputs"]["heat_method"] = "coupled"
        # v5: kinetics option and the coupled Estimate path, short runs
        w.kin_box.setCurrentIndex(1); app.processEvents()
        rk = bh.solve_1d_with_hearth(bc.params_from_case(w.case), "estimate", max_iter=40, max_outer=2, verbose=False)
        w.run_case = copy.deepcopy(w.case); w.run_finished(rk); app.processEvents()
        for i in range(w.result.tabs.count()):
            w.result.tabs.setCurrentIndex(i); app.processEvents()
        for i in range(w.result.inside.box.count()):
            w.result.tabs.setCurrentIndex(1); w.result.inside.box.setCurrentIndex(i); app.processEvents()
        out.append(f"coupled estimate, later-onset kinetics: hot metal {rk['hearth']['T_hm']:.0f} K")
        w.kin_box.setCurrentIndex(0); app.processEvents()
        # hearth (1-D) and the 2-D ring model, short runs
        w.model_box.setCurrentIndex(m.MODELS.index("1970b")); w.mode_box.setCurrentIndex(0); app.processEvents()
        Ph = bc.params_from_case(w.case)
        rh = bh.solve_1d_with_hearth(Ph, max_iter=40, max_outer=2, verbose=False)
        w.run_case = copy.deepcopy(w.case); w.run_finished(rh); app.processEvents()
        out.append(f"1-D + hearth: hot metal {rh['hearth']['T_hm']:.0f} K")
        # v6: PCI, burden mix, charging program (preview and 2-D with the charging profile), design check
        w.setup.tabs.setCurrentWidget(w.setup.charging); w.setup.charging.refresh(); w.setup.charging.add_material("Pellets"); app.processEvents()
        w.case["inputs"]["W_pci"] = 8000.0; w.case["inputs"]["burden_mix"]["on"] = False
        rp = bh.solve_1d_with_hearth(bc.params_from_case(w.case), max_iter=40, max_outer=2, verbose=False)
        out.append(f"PCI 8 t/hr: RAFT {rp['rw']['Tt']:.0f} K, hot metal {rp['hearth']['T_hm']:.0f} K")
        w.case["inputs"]["W_pci"] = 0.0
        w.setup.charging.use_for_2d(); app.processEvents()
        w.dim_box.setCurrentIndex(1); app.processEvents()
        P2 = bc.params_from_case(w.case)
        r2 = bf2d.solve_2d(P2, n=2, max_split=2, max_iter=40, verbose=False)
        import bfdesign
        out.append(f"design check rows: {len(bfdesign.checks(r2))}, charging profile used: {r2.get('charging') is not None}")
        w.run_case = copy.deepcopy(w.case); w.run_finished(r2); app.processEvents()
        for i in range(w.result.tabs.count()):
            w.result.tabs.setCurrentIndex(i); app.processEvents()
        bc.export_excel(os.path.join(d, "t_2d.xlsx"), w.case, r2)
        w.setup.tabs.setCurrentIndex(0); app.processEvents()
        out.append(f"2-D (2 rings): top gas T {r2['T'][0]:.1f} K, hot metal {r2['hearth']['T_hm']:.0f} K")
        # the real run path (the worker the Run button uses), 1-D with hearth and 2-D
        for dim in ("1D", "2D"):
            w.case["dim"] = dim; w.case["inputs"]["n_rings"] = 2
            Pw = bc.params_from_case(w.case); got = []
            wk = SolverWorker(Pw, None, dict(w.case["solver"], max_iter=30), "analyse", dim)
            wk.finished.connect(got.append); wk.failed.connect(lambda t: got.append(RuntimeError(t))); wk.progress.connect(w.progress.update)
            wk.run()
            if not got or isinstance(got[0], Exception):
                raise RuntimeError(f"worker {dim} failed: {got[0] if got else 'no result'}")
            w.run_case = copy.deepcopy(w.case); w.run_finished(got[0]); app.processEvents()
            out.append(f"worker {dim}: ok")
        # v8.1: 2-D grid model (Yagi 1982), short run with 3 columns and 3 sweeps; both 2-D plots
        P8 = bc.params_from_case(dict(w.case, inputs=dict(w.case["inputs"], n_cols=3, grid_rows=61)))
        r8 = bfyagi.solve_v9(P8, n_rings=2, nr=3, max_iter=3, ring_split=1, verbose=False, n_grid=61, steps_max_iter=60)
        w.run_case = copy.deepcopy(w.case); w.run_finished(r8); app.processEvents()
        for i in range(w.result.tabs.count()):
            w.result.tabs.setCurrentIndex(i); app.processEvents()
            if w.result.tabs.tabText(i) == "2-D":
                for k in range(w.result.sw2d.box.count()):
                    w.result.sw2d.box.setCurrentIndex(k); app.processEvents()
                    pp = w.result.sw2d.current()[2]; n_p = pp.pbox.count()
                    for _ in range(n_p): pp._step(1); app.processEvents()               # v8.2: every plot one by one
                    pp.pbox.setCurrentIndex(n_p - 1); app.processEvents()               # and all together
                    out.append(f"2-D sheet {k + 1}: {n_p - 1} plots, one at a time OK")
        out.append(f"v9 three steps (1-D → 2 rings → 3-column grid): top gas {r8['T'][0]:.0f} K, pressure drop {r8['grid']['dp']:.0f} kgf/m², "
                   f"steps kept: {list(r8['steps'])}, runs in list: {len(w.runs)}")
        w.dim_box.setCurrentIndex(2); app.processEvents(); w.dim_box.setCurrentIndex(0); app.processEvents()
        # v7: the simple view (quick setup, fewer tabs and plots), 1-D and 2-D results
        w.expert_box.setChecked(False); app.processEvents()
        w.setup.quick.refresh(); w.mode_box.setCurrentIndex(1); w.mode_box.setCurrentIndex(0); app.processEvents()
        for i in range(w.result.tabs.count()):
            w.result.tabs.setCurrentIndex(i); app.processEvents()
        for i in range(w.result.inside.box.count()):
            w.result.tabs.setCurrentIndex(1); w.result.inside.box.setCurrentIndex(i); app.processEvents()
        w.result.run_box.setCurrentIndex(0); app.processEvents()
        vis = [w.result.tabs.tabText(i) for i in range(w.result.tabs.count())
               if not hasattr(w.result.tabs, "isTabVisible") or w.result.tabs.isTabVisible(i)]
        out.append(f"simple view: result tabs {vis}, plots {w.result.inside.box.count()}")
        w.expert_box.setChecked(True); app.processEvents()
        print("SELFTEST OK:", *out); code = 0
    except Exception:
        traceback.print_exc(); print("SELFTEST FAILED"); code = 1
    w.close(); log.flush(); log.close(); os._exit(code)


def main():
    import multiprocessing
    multiprocessing.freeze_support()                 # the 2-D model solves rings in parallel processes (also in the .exe)
    if "--selftest" in sys.argv:
        selftest()
    bp.setup_style()
    app = QApplication(sys.argv); app.setApplicationName(APP_NAME); app.setStyle("Fusion")
    w = MainWindow(); w.show()
    sys.exit((getattr(app, "exec", None) or app.exec_)())


if __name__ == "__main__":
    main()
