"""
Pipe Network Editor — PyQt6 GUI for foamForNuclear 1D-TH solver setup.

Generates a Python script that:
  1. Builds the BlockMesh using add_pipe_1D_from_direction / connect_pipes_custom_names
  2. Calls generate_pipe_network_bc(...) to write boundary condition files
"""

from __future__ import annotations

import importlib
import inspect
import math
import os
import re
import subprocess
import sys
from collections import defaultdict
from typing import Optional

from PyQt6.QtCore import (
    QLineF, QPointF, QRectF, QSizeF, Qt, QThread, QTimer, pyqtSignal,
)
from PyQt6.QtGui import (
    QBrush, QColor, QFont, QPainter, QPainterPath, QPen,
    QKeySequence, QAction,
)
from PyQt6.QtWidgets import (
    QApplication, QCheckBox, QComboBox, QDialog, QDialogButtonBox,
    QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGraphicsItem,
    QGraphicsPathItem, QGraphicsRectItem, QGraphicsScene,
    QGraphicsSimpleTextItem, QGraphicsView, QGroupBox, QHBoxLayout,
    QLabel, QLineEdit, QMainWindow, QMessageBox, QPlainTextEdit,
    QPushButton, QScrollArea, QSizePolicy, QSpinBox, QSplitter,
    QTabWidget, QTextEdit, QToolBar, QVBoxLayout, QWidget,
)

try:
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
    from matplotlib.figure import Figure
    import matplotlib.pyplot as _plt
    _HAS_MPL = True
except ImportError:
    _HAS_MPL = False

# --------------------------------------------------------------------------- #
# Colour palette
# --------------------------------------------------------------------------- #
_C_BG          = QColor("#1e1e2e")
_C_GRID        = QColor("#313244")
_C_PIPE        = QColor("#45475a")
_C_PIPE_SEL    = QColor("#cba6f7")
_C_PIPE_BORDER = QColor("#89b4fa")
_C_PIPE_TEXT   = QColor("#cdd6f4")
_C_CELL        = QColor("#585b70")
_C_CELL_NUM    = QColor("#a6e3a1")
_C_CONN        = QColor("#89dceb")
_C_CONN_SEL    = QColor("#f38ba8")
_C_PUMP        = QColor("#fab387")
_C_INLET       = QColor("#a6e3a1")
_C_OUTLET      = QColor("#f38ba8")
_C_PORT_IN     = QColor("#a6e3a1")
_C_PORT_OUT    = QColor("#f38ba8")
_C_PANEL_BG    = QColor("#181825")
_C_PANEL_FG    = QColor("#cdd6f4")

_PORT_R       = 7    # port circle radius
_PIPE_W       = 100  # pipe width in scene (px)
_PIPE_H       = 140  # fallback pipe height (used for initial placement offset)
_HEADER_H     = 28   # header bar height (px)
_MIN_CELL_PX  = 20   # minimum height per cell (px)
_PX_PER_UNIT  = 50   # pixels per metre of pipe length

# --------------------------------------------------------------------------- #
# Physics model specs — auto-discovered from the foamForNuclear API
# --------------------------------------------------------------------------- #

# Human-readable labels and spinbox ranges for well-known parameter names.
# Only this dict needs manual updates when truly new parameter *names* appear.
_PARAM_META: dict[str, tuple] = {
    # name                   label                                       lo      hi      dec
    "coeff":           ("Coefficient [-]",                               -1e9,   1e9,    6),
    "exp":             ("Exponent [-]",                                  -20.0,  20.0,   6),
    "const":           ("Constant term [-]",                             -1e9,   1e9,    6),
    "surfaceRoughness":("Surface roughness [m]",                          0,      1.0,   9),
    "value":           ("Value",                                          0,      1e9,   6),
    "pinDiameter":     ("Pin diameter [m]",                               0,      1.0,   6),
    "wireDiameter":    ("Wire diameter [m]",                              0,      1.0,   6),
    "wireLeadLen":     ("Wire lead length [m]",                           0,      10.0,  6),
    "wetWrapPerimeter":("Wet wrap perimeter [m]",                         0,      100.0, 6),
    "numberOfPins":    ("Number of pins [-]",                             0,      1e6,   1),
    "expRe":                ("Re exponent [-]",                           -10.0,  10.0,   6),
    "expPr":                ("Pr exponent [-]",                           -10.0,  10.0,   6),
    "addH":                 ("Additional h [W/m²·K]",                      0,      1e7,   2),
    "pinPitch":             ("Pin pitch [m]",                              0,      1.0,   6),
    "absoluteSurfaceRoughness":("Absolute surface roughness [m]",          0,      1.0,   9),
    "useExplicitHeatFlux":  ("Use explicit heat flux (0=no, 1=yes) [-]",   0,      1.0,   0),
    "rho":             ("Density ρ [kg/m³]",                              0,      1e5,   4),
    "rho0":            ("Reference density ρ₀ [kg/m³]",                  0,      1e5,   4),
    "Cp":              ("Heat capacity Cp [J/kg·K]",                      0,      1e6,   2),
    "mu":              ("Viscosity μ [Pa·s]",                             0,      1.0,   9),
    "kappa":           ("Conductivity κ [W/m·K]",                         0,      1e4,   3),
    "Pr":              ("Prandtl Pr [-]",                                 0,      1e4,   9),
    "molWeight":       ("Molar mass [g/mol]",                             0,      1e4,   4),
    "T0":              ("Reference temperature T₀ [K]",                   0,      5000,  2),
    "beta":            ("Thermal expansion β [1/K]",                      0,      1.0,   9),
    "R":               ("Pressure-density coeff R [J/kg]",                0,      1e6,   2),
    "T":               ("Temperature T [K]  (evaluates WaterPolynomial at T)", 200, 700, 2),
    # power models
    "volumetricArea":       ("Volumetric area [m²/m³]",              0,   1e5,  2),
    "powerDensity":         ("Power density [W/m³]",                 0,   1e12, 2),
    "innerRadius":          ("Inner radius [m]",                     0,   1.0,  6),
    "outerRadius":          ("Outer radius [m]",                     0,   1.0,  6),
    "meshSize":             ("Mesh size [m]",                        0,   1.0,  6),
    "k":                    ("Thermal conductivity κ [W/m·K]",       0,   1e4,  3),
    "fuelInnerRadius":      ("Fuel inner radius [m]",                0,   1.0,  6),
    "fuelOuterRadius":      ("Fuel outer radius [m]",                0,   1.0,  6),
    "cladInnerRadius":      ("Clad inner radius [m]",                0,   1.0,  6),
    "cladOuterRadius":      ("Clad outer radius [m]",                0,   1.0,  6),
    "fuelMeshSize":         ("Fuel mesh size [m]",                   0,   1.0,  6),
    "cladMeshSize":         ("Clad mesh size [m]",                   0,   1.0,  6),
    "fuelK":                ("Fuel conductivity κ [W/m·K]",          0,   1e4,  3),
    "cladK":                ("Clad conductivity κ [W/m·K]",          0,   1e4,  3),
    "fuelRho":              ("Fuel density [kg/m³]",                 0,   1e5,  4),
    "cladRho":              ("Clad density [kg/m³]",                 0,   1e5,  4),
    "fuelCp":               ("Fuel heat capacity [J/kg·K]",          0,   1e6,  2),
    "cladCp":               ("Clad heat capacity [J/kg·K]",          0,   1e6,  2),
    "fuelT":                ("Fuel temperature T [K]",               0,   5000, 2),
    "cladT":                ("Clad temperature T [K]",               0,   5000, 2),
    "powerDensityNeutronics":("Neutronics power density [W/m³]",     0,   1e12, 2),
    "pebbleSurfaceTemperatureGuess":("Pebble surface T guess [K]",   0,   5000, 2),
    "pebbleCoreRadius":     ("Pebble core radius [m]",               0,   1.0,  6),
    "pebbleMatrixRadius":   ("Pebble matrix radius [m]",             0,   1.0,  6),
    "pebbleShellRadius":    ("Pebble shell radius [m]",              0,   1.0,  6),
    "trisoFuelRadius":      ("TRISO fuel radius [m]",                0,   0.01, 6),
    "trisoBufferRadius":    ("TRISO buffer radius [m]",              0,   0.01, 6),
    "trisoInnerPyCRadius":  ("TRISO inner PyC radius [m]",           0,   0.01, 6),
    "trisoSiCRadius":       ("TRISO SiC radius [m]",                 0,   0.01, 6),
    "trisoOuterPyCRadius":  ("TRISO outer PyC radius [m]",           0,   0.01, 6),
    "nTRISO":               ("Number of TRISO particles [-]",        0,   1e7,  0),
}

# Sensible fallback defaults for required (no-default) init params in porous models.
# Only this dict needs updating when a new param name with no __init__ default is added.
_PARAM_DEFAULTS: dict[str, float] = {
    "coeff":            1.0,
    "exp":              1.0,
    "const":            0.0,
    "surfaceRoughness": 1e-5,
    "value":            100.0,
    "pinDiameter":      0.006,
    "wireDiameter":     0.001,
    "wireLeadLen":      0.1,
    "wetWrapPerimeter": 1.0,
    "numberOfPins":     271.0,
    "expRe":            0.8,
    "expPr":            0.8,
    "addH":             1000.0,
    "pinPitch":         0.008,
    # power models
    "T":                600.0,
    "Cp":               500.0,
    "rho":              7000.0,
    "volumetricArea":   1000.0,
    "powerDensity":     1e6,
    "innerRadius":      0.003,
    "outerRadius":      0.005,
    "meshSize":         0.001,
    "k":                15.0,
    "fuelInnerRadius":  0.0,
    "fuelOuterRadius":  0.004,
    "cladInnerRadius":  0.0041,
    "cladOuterRadius":  0.0047,
    "fuelMeshSize":     0.001,
    "cladMeshSize":     0.0005,
    "fuelK":            3.0,
    "cladK":            16.0,
    "fuelRho":          10960.0,
    "cladRho":          6500.0,
    "fuelCp":           247.0,
    "cladCp":           330.0,
    "fuelT":            1200.0,
    "cladT":            600.0,
    "powerDensityNeutronics": 1e6,
    "pebbleSurfaceTemperatureGuess": 1000.0,
    "pebbleCoreRadius":  0.013,
    "pebbleMatrixRadius": 0.025,
    "pebbleShellRadius": 0.030,
    "trisoFuelRadius":   2e-4,
    "trisoBufferRadius": 3.1e-4,
    "trisoInnerPyCRadius": 3.55e-4,
    "trisoSiCRadius":    3.9e-4,
    "trisoOuterPyCRadius": 4.3e-4,
    "nTRISO":            11000.0,
}

# Populated at import time; surfaced as a startup dialog if non-empty.
_DISCOVERY_WARNINGS: list = []

_SKIP_PARAMS = frozenset({
    "name", "of", "zones", "self", "cls", "region", "ext",
    "regimeMap", "forcedConvectionModel", "naturalConvectionModel",
    "condensationModel", "boilingModel", "args", "kwargs",
})
# Instance vars that are internal to thermo objects and not user-editable
_SKIP_INST_VARS = frozenset({
    "thermoType", "description", "pRef", "mixture", "Hf", "Sf", "folder",
})
# Thermo classes that are not single-phase liquid models (gases, multi-phase, base)
_SKIP_THERMO_CLASSES = frozenset({
    "BaseThermophysicalProperty", "MultiPhase",
    "AirPerfectGas",
    "Hydrogen", "HydrogenPengRobinsonGas", "HydrogenPerfectGas",
    "SodiumVapourPerfectGas", "WaterVapourPerfectGas",
    "LeadBoussinesq",
})
_SKIP_DRAG_CLASSES  = frozenset({"DragByRegime", "DragModel"})
_SKIP_HT_CLASSES    = frozenset({"HTByRegime", "NusseltAndWallByRegime", "HTModel",
                                   "HeatTransferModel", "ByRegime"})
_SKIP_POWER_CLASSES = frozenset({"PowerModel", "FixedTemperatureFMU"})


def _discover_porous_models(module_path: str,
                             skip_classes: frozenset,
                             ) -> "dict[str, list[tuple[str, float]]]":
    """Return {class_name: [(param, default), ...]} for each model class in *module_path*.

    Params with no default in __init__ are included if their name is in _PARAM_META
    (the meta dict provides the fallback default value).
    """
    result: dict = {"none": []}
    try:
        mod = importlib.import_module(module_path)
        for cls_name, cls in sorted(inspect.getmembers(mod, inspect.isclass)):
            # Accept classes from the package (may live in sub-modules like _models)
            if not cls.__module__.startswith(module_path):
                continue
            if cls_name in skip_classes or cls_name.startswith("_"):
                continue
            params: list = []
            try:
                sig = inspect.signature(cls.__init__)
            except (ValueError, TypeError):
                continue
            for pname, p in sig.parameters.items():
                if pname in _SKIP_PARAMS:
                    continue
                if p.default is inspect.Parameter.empty:
                    if pname in _PARAM_DEFAULTS:
                        # Known numeric param — include it
                        params.append((pname, _PARAM_DEFAULTS[pname]))
                        if pname not in _PARAM_META:
                            _DISCOVERY_WARNINGS.append(
                                f"[_PARAM_META]     {cls_name}.{pname}  — add label/range entry")
                    elif pname in _PARAM_META:
                        # In meta (we know it's numeric) but missing a fallback default
                        _DISCOVERY_WARNINGS.append(
                            f"[_PARAM_DEFAULTS]  {cls_name}.{pname}  — required numeric param; "
                            f"add:  \"{pname}\": <default_value>,")
                    # else: unknown type (likely string/object) — skip silently
                    continue
                if not isinstance(p.default, (int, float)):
                    continue
                params.append((pname, float(p.default)))
                if pname not in _PARAM_META:
                    _DISCOVERY_WARNINGS.append(
                        f"[_PARAM_META]     {cls_name}.{pname}  — add label/range entry")
            result[cls_name] = params
    except Exception:
        pass
    return result


def _discover_thermo_specs() -> "tuple[dict, dict, dict, list]":
    """Introspect foamForNuclear.thermo to build (specs, defaults, ctor_params, models)."""
    specs:       dict = {}
    defaults:    dict = {}
    ctor_params: dict = {}
    models:      list = []

    # Classes with built-in polynomial fits — no settable numeric attrs shown to user
    _NO_PARAMS = frozenset({"SodiumPolynomial", "WaterPolynomial"})

    try:
        import foamForNuclear.thermo as _thermo_mod

        for cls_name, cls in inspect.getmembers(_thermo_mod, inspect.isclass):
            if not cls.__module__.startswith("foamForNuclear.thermo"):
                continue
            if cls_name.startswith("_") or cls_name in _SKIP_THERMO_CLASSES:
                continue

            # ── Constructor params beyond region/ext ────────────────────────
            ctor: dict = {}
            try:
                sig = inspect.signature(cls.__init__)
                for pname, p in sig.parameters.items():
                    if pname in _SKIP_PARAMS:
                        continue
                    if p.default is inspect.Parameter.empty:
                        ctor[pname] = 300.0   # required positional arg — use sensible seed
                    elif isinstance(p.default, (int, float)):
                        ctor[pname] = float(p.default)
            except Exception:
                pass

            if cls_name in _NO_PARAMS:
                specs[cls_name]       = []
                defaults[cls_name]    = {}
                ctor_params[cls_name] = {}
                models.append(cls_name)
                continue

            # ── Instantiate to probe instance dict ──────────────────────────
            try:
                inst = cls(**ctor, region="__probe__")
            except Exception:
                try:
                    inst = cls(region="__probe__")
                except Exception:
                    continue

            row_list:     list = []
            row_defaults: dict = {}

            # Ctor-only params first (e.g. WaterConst's T)
            for pname, pdef in ctor.items():
                label, lo, hi, dec = _PARAM_META.get(pname, (pname, 0, 1e9, 6))
                row_list.append((pname, label, lo, hi, dec, pdef))
                row_defaults[pname] = pdef

            # Instance dict — only scan when no ctor params drive the model.
            # (If ctor params exist, instance vars are typically derived from them.)
            if not ctor:
                for vname, val in vars(inst).items():
                    if vname in _SKIP_PARAMS or vname in _SKIP_INST_VARS:
                        continue
                    if vname in row_defaults:
                        continue
                    if not isinstance(val, (int, float)) or val is None:
                        continue
                    label, lo, hi, dec = _PARAM_META.get(vname, (vname, 0, 1e9, 6))
                    row_list.append((vname, label, lo, hi, dec, float(val)))
                    row_defaults[vname] = float(val)
                    if vname not in _PARAM_META:
                        _DISCOVERY_WARNINGS.append(
                            f"[_PARAM_META]     {cls_name}.{vname}  — add label/range entry")

            if row_list:
                specs[cls_name]       = row_list
                defaults[cls_name]    = row_defaults
                ctor_params[cls_name] = ctor
                models.append(cls_name)

    except Exception:
        pass

    # Always include Custom (constant) as the final entry
    _custom_spec = [
        ("rho",       "Density ρ [kg/m³]",         0, 1e5, 4, 1000.0),
        ("Cp",        "Heat capacity Cp [J/kg·K]",  0, 1e6, 2, 4200.0),
        ("mu",        "Viscosity μ [Pa·s]",         0, 1.0, 9, 1e-3),
        ("kappa",     "Conductivity κ [W/m·K]",     0, 1e4, 4, 0.6),
        ("Pr",        "Prandtl Pr [-]",             0, 1e4, 4, 7.0),
        ("molWeight", "Molar mass [g/mol]",         0, 1e4, 4, 18.0),
    ]
    if "Custom (constant)" not in specs:
        specs["Custom (constant)"]       = _custom_spec
        defaults["Custom (constant)"]    = {pn: pd for pn, _, _, _, _, pd in _custom_spec}
        ctor_params["Custom (constant)"] = {}
        models.append("Custom (constant)")

    return specs, defaults, ctor_params, models


# Build all model dicts at import time (falls back gracefully if API is unavailable)
_DRAG_MODELS  = _discover_porous_models(
    "foamForNuclear.porous_medium.drag", _SKIP_DRAG_CLASSES)
_HT_MODELS    = _discover_porous_models(
    "foamForNuclear.porous_medium.heat_transfer", _SKIP_HT_CLASSES)
_POWER_MODELS = _discover_porous_models(
    "foamForNuclear.porous_medium.power_models", _SKIP_POWER_CLASSES)

_THERMO_SPECS, _THERMO_DEFAULTS, _THERMO_CTOR_PARAMS, _ = _discover_thermo_specs()

# Button styles for model-picker buttons in the properties panel
_BTN_DRAG_STYLE = (
    "QPushButton { background: #313244; color: #89dceb; border: 1px solid #45475a; "
    "padding: 4px 6px; text-align: left; } "
    "QPushButton:hover { background: #3d3f51; }")
_BTN_HT_STYLE = (
    "QPushButton { background: #313244; color: #a6e3a1; border: 1px solid #45475a; "
    "padding: 4px 6px; text-align: left; } "
    "QPushButton:hover { background: #3d3f51; }")
_BTN_POWER_STYLE = (
    "QPushButton { background: #313244; color: #fab387; border: 1px solid #45475a; "
    "padding: 4px 6px; text-align: left; } "
    "QPushButton:hover { background: #3d3f51; }")
_BTN_FLUID_STYLE = (
    "QPushButton { background: #313244; color: #cba6f7; border: 1px solid #45475a; "
    "padding: 3px 8px; text-align: left; } "
    "QPushButton:hover { background: #3d3f51; }")

# Per-field BC specs for free-boundary ports.
# Format: field → { bc_type → [(param_name, label, lo, hi, decimals, default), ...] }
_PORT_BC_SPECS: dict = {
    "T": {
        "fixedValue":   [("value",      "Value [K]",             0,    5000, 2, 300.0)],
        "zeroGradient": [],
        "inletOutlet":  [("inletValue", "Inlet value [K]",       0,    5000, 2, 300.0)],
        "calculated":   [("value",      "Value [K]",             0,    5000, 2, 300.0)],
    },
    "U": {
        "fixedValue":                  [("Ux", "Ux [m/s]", -1e4, 1e4, 4, 0.0),
                                        ("Uy", "Uy [m/s]", -1e4, 1e4, 4, 0.0),
                                        ("Uz", "Uz [m/s]", -1e4, 1e4, 4, 1.0)],
        "zeroGradient":                [],
        "slip":                        [],
        "noSlip":                      [],
        "pressureInletOutletVelocity": [],
        "symmetry":                    [],
        "inletOutlet":                 [("inletUx", "Inlet Ux [m/s]", -1e4, 1e4, 4, 0.0),
                                        ("inletUy", "Inlet Uy [m/s]", -1e4, 1e4, 4, 0.0),
                                        ("inletUz", "Inlet Uz [m/s]", -1e4, 1e4, 4, 1.0)],
        "flowRateInletVelocity":       [("massFlowRate", "Mass flow rate [kg/s]",
                                         -1e6, 1e6, 6, 1.0)],
    },
    "p_rgh": {
        "fixedValue":        [("value",  "Value [Pa]",              -1e9, 1e9, 2, 0.0)],
        "zeroGradient":      [],
        "fixedFluxPressure": [("value",  "Value [Pa]",              -1e9, 1e9, 2, 1e5)],
        "calculated":        [("value",  "Value [Pa]",              -1e9, 1e9, 2, 1e5)],
        "prghPressure":      [("p",      "Static pressure p [Pa]",  -1e9, 1e9, 2, 1e5)],
        "prghTotalPressure": [("p0",     "Total pressure p₀ [Pa]",  -1e9, 1e9, 2, 1e5)],
        "inletOutlet":       [("inletValue", "Inlet value [Pa]",    -1e9, 1e9, 2, 1e5)],
    },
    "k": {
        "fixedValue":      [("value",      "k [m²/s²]",       0, 1e6, 9, 1e-6)],
        "zeroGradient":    [],
        "inletOutlet":     [("inletValue", "Inlet k [m²/s²]", 0, 1e6, 9, 1e-6)],
        "kqRWallFunction": [("value",      "Wall k [m²/s²]",  0, 1e6, 9, 1e-6)],
    },
    "epsilon": {
        "fixedValue":          [("value",      "ε [m²/s³]",       0, 1e9, 9, 1e-6)],
        "zeroGradient":        [],
        "inletOutlet":         [("inletValue", "Inlet ε [m²/s³]", 0, 1e9, 9, 1e-6)],
        "epsilonWallFunction": [("value",      "Wall ε [m²/s³]",  0, 1e9, 9, 1e-6)],
    },
}

# Default per-port BCs (used when a pipe is first created)
_DEFAULT_INLET_BCS: dict = {
    "T":       {"type": "fixedValue",   "params": {"value": 300.0}},
    "U":       {"type": "fixedValue",   "params": {"Ux": 0.0, "Uy": 0.0, "Uz": 1.0}},
    "p_rgh":   {"type": "zeroGradient", "params": {}},
    "k":       {"type": "fixedValue",   "params": {"value": 1e-6}},
    "epsilon": {"type": "fixedValue",   "params": {"value": 1e-6}},
}
_DEFAULT_OUTLET_BCS: dict = {
    "T":       {"type": "zeroGradient", "params": {}},
    "U":       {"type": "zeroGradient", "params": {}},
    "p_rgh":   {"type": "zeroGradient", "params": {}},
    "k":       {"type": "zeroGradient", "params": {}},
    "epsilon": {"type": "zeroGradient", "params": {}},
}

# Default controlDict / time-control settings
_TIME_CONTROL_DEFAULTS: dict = {
    'startFrom':         'latestTime',   # latestTime | startTime | firstTime
    'startTime':         0.0,
    'endTime':           1000.0,
    'deltaT':            0.001,
    'adjustTimeStep':    True,
    'maxCo':             20.0,
    'maxDeltaT':         150.0,
    'writeControl':      'adjustableRunTime',  # adjustableRunTime | runTime | timeStep | cpuTime | clockTime
    'writeInterval':     250.0,
    'purgeWrite':        0,
    'writeFormat':       'ascii',        # ascii | binary
    'writePrecision':    6,
    'writeCompression':  False,
    'timeFormat':        'general',      # general | fixed | scientific
    'timePrecision':     6,
    'runTimeModifiable': True,
}

# --------------------------------------------------------------------------- #
# Data model
# --------------------------------------------------------------------------- #

class PortSide:
    INLET  = "inlet"
    OUTLET = "outlet"


class PumpData:
    """Pump model parameters (homologous or polynomial)."""
    def __init__(self):
        self.enabled      : bool  = False
        self.model_type   : str   = "homologous"   # "homologous" | "polynomial"
        # --- homologous params ---
        self.QR           : float = 1.0
        self.HR           : float = 1.0
        self.omegaR       : float = 100.0
        self.omega0       : float = 100.0
        self.inertia      : float = 100.0
        self.TR           : float = 100.0
        self.rhoR         : float = 900.0
        # --- trip model (homologous only) ---
        self.trip_type    : str   = "none"   # "none" | "time" | "coded"
        self.trip_time    : float = 5.0
        # --- polynomial params ---
        self.poly_coeffs  : str   = "1.2e4 -800 15"   # space-separated
        self.poly_nominal_speed : float = 1500.0
        self.poly_speed_table   : str   = ""    # "t0 N0; t1 N1; ..." or empty

    def to_dict(self) -> dict:
        return {k: getattr(self, k) for k in (
            'enabled', 'model_type',
            'QR', 'HR', 'omegaR', 'omega0', 'inertia', 'TR', 'rhoR',
            'trip_type', 'trip_time',
            'poly_coeffs', 'poly_nominal_speed', 'poly_speed_table',
        )}


class PipeData:
    """All user-editable parameters for a pipe component."""
    _count = 0

    def __init__(self):
        PipeData._count += 1
        self.creation_idx : int   = PipeData._count   # monotonic; used for ordering
        self.name         : str   = f"pipe{PipeData._count}"
        self.length    : float = 10.0
        self.dh        : float = 1.0
        self.n         : int   = 10
        self.dir_x     : float = 0.0
        self.dir_y     : float = 0.0
        self.dir_z     : float = 1.0
        self.elbow_r   : float = 1.0
        self.rotation_deg : float = 0.0   # arbitrary angle in degrees
        # Origin position (only used for root pipes with no incoming connection)
        self.orig_x    : float = 0.0
        self.orig_y    : float = 0.0
        self.orig_z    : float = 0.0
        # Per-port BC config (auto-used when the port has no connection)
        import copy as _copy
        self.inlet_bcs : dict = _copy.deepcopy(_DEFAULT_INLET_BCS)
        self.outlet_bcs: dict = _copy.deepcopy(_DEFAULT_OUTLET_BCS)
        # Porous structure (Dh defaults to the pipe mesh Dh; always generated in script)
        self.structure_dh     : float = self.dh  # porous-medium hydraulic diameter [m]
        self.structure_vf     : float = 0.5      # volumeFraction [-]
        # Drag / heat-transfer model
        self.drag_model   : str  = "none"
        self.drag_params  : dict = {}
        self.ht_model     : str  = "none"
        self.ht_params    : dict = {}
        self.power_model  : str  = "none"
        self.power_params : dict = {}


class ConnectionData:
    """Metadata for a connection between two pipe ports."""
    def __init__(self):
        self.loss_coeff: float = 0.0
        self.pump      : PumpData = PumpData()


# --------------------------------------------------------------------------- #
# Graphics items
# --------------------------------------------------------------------------- #

class PortItem(QGraphicsRectItem):
    """
    Port circle at inlet (green, top) or outlet (orange, bottom) of a PipeItem.
    Drag from an outlet port to start a connection.
    """

    def __init__(self, side: str, parent: "PipeItem"):
        r = _PORT_R
        super().__init__(-r, -r, 2*r, 2*r, parent)
        self.side   = side
        self._pipe  = parent
        color = _C_PORT_IN if side == PortSide.INLET else _C_PORT_OUT
        self.setBrush(QBrush(color))
        self.setPen(QPen(Qt.PenStyle.NoPen))
        self.setZValue(3)
        self.setAcceptHoverEvents(True)
        self.setCursor(Qt.CursorShape.CrossCursor)
        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIsSelectable, False)

    def scene_center(self) -> QPointF:
        return self.mapToScene(QPointF(0, 0))

    def hoverEnterEvent(self, event):
        self.setBrush(QBrush(QColor("white")))
        self.setScale(1.4)
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event):
        color = _C_PORT_IN if self.side == PortSide.INLET else _C_PORT_OUT
        self.setBrush(QBrush(color))
        self.setScale(1.0)
        super().hoverLeaveEvent(event)

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            scene = self.scene()
            if scene and hasattr(scene, 'start_wiring') and not scene.is_wiring:
                # First click — start wiring from this port
                scene.start_wiring(self)
                event.accept()
                return
        super().mousePressEvent(event)


class PipeItem(QGraphicsRectItem):
    """
    Visual representation of a 1D pipe component.

    The rectangle shows:
    - Pipe name at top
    - Cell grid (numbered 0…n-1) in the body
    - Inlet port at top-center, outlet port at bottom-center
    """

    def __init__(self, data: PipeData, x: float = 0, y: float = 0):
        super().__init__(0, 0, _PIPE_W, _PIPE_H)
        self.data         = data
        self._connections : list["ConnectionItem"] = []
        self._field_colors: list = []   # per-cell QColor list for results overlay

        self.setPos(x, y)
        self.setTransformOriginPoint(_PIPE_W / 2, _PIPE_H / 2)
        self.setRotation(data.rotation_deg)
        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIsMovable)
        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIsSelectable)
        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemSendsGeometryChanges)
        self.setZValue(1)

        self._build_visuals()

    # ---------------------------------------------------------------------- #

    def _build_visuals(self):
        """Rebuild child items (call after data changes)."""
        # Remove old children except ports
        for child in self.childItems():
            if not isinstance(child, PortItem):
                child.setParentItem(None)

        w = _PIPE_W
        n = max(self.data.n, 1)
        length = max(self.data.length, 0.01)

        # Proportional height: driven by physical length AND cell count
        cell_h  = max(_MIN_CELL_PX, int(length * _PX_PER_UNIT / n))
        total_h = _HEADER_H + n * cell_h

        self.setRect(0, 0, w, total_h)
        self.setTransformOriginPoint(w / 2, total_h / 2)
        self.setBrush(QBrush(_C_PIPE))
        self.setPen(QPen(_C_PIPE_BORDER, 2))

        # ── Header bar ────────────────────────────────────────────────────── #
        hdr = QGraphicsRectItem(0, 0, w, _HEADER_H, self)
        hdr.setBrush(QBrush(QColor("#313244")))
        hdr.setPen(QPen(Qt.PenStyle.NoPen))
        hdr.setZValue(2)

        name_lbl = QGraphicsSimpleTextItem(self.data.name, hdr)
        name_lbl.setFont(QFont("Monospace", 8, QFont.Weight.Bold))
        name_lbl.setBrush(QBrush(_C_PIPE_TEXT))
        name_lbl.setPos(4, 2)

        dim_str = f"L={self.data.length}  Dh={self.data.dh}  n={n}"
        dim_lbl = QGraphicsSimpleTextItem(dim_str, hdr)
        dim_lbl.setFont(QFont("Monospace", 5))
        dim_lbl.setBrush(QBrush(QColor("#7f849c")))
        dim_lbl.setPos(4, 14)

        # ── Cell blocks: cell 0 at bottom (inlet), cell n-1 at top (outlet) ─ #
        # (TRACE/SNAP convention: flow enters at bottom, exits at top)
        draw_nums  = cell_h >= 12
        cell_font  = QFont("Monospace", 6)
        _C_CELL_B  = QColor("#505468")   # alternate cell shade

        for i in range(n):
            # cell n-1 just below header, cell 0 at the very bottom
            cy    = _HEADER_H + (n - 1 - i) * cell_h
            if self._field_colors and i < len(self._field_colors):
                color = self._field_colors[i]
            else:
                color = _C_CELL if i % 2 == 0 else _C_CELL_B
            rect  = QGraphicsRectItem(0, cy, w, cell_h, self)
            rect.setBrush(QBrush(color))
            rect.setPen(QPen(_C_PIPE_BORDER, 0.5))
            rect.setZValue(1)

            if draw_nums:
                num = QGraphicsSimpleTextItem(str(i), rect)
                num.setFont(cell_font)
                num.setBrush(QBrush(_C_CELL_NUM))
                num.setPos(w / 2 - 5, cell_h / 2 - 5)
                num.setZValue(2)

        # ── Inlet/outlet badges (topology-based: free ports) ─────────────── #
        is_free_outlet = not any(c.src_pipe is self for c in self._connections)
        is_free_inlet  = not any(c.dst_pipe is self for c in self._connections)

        if is_free_outlet:
            mk = QGraphicsSimpleTextItem("OUT", self)
            mk.setFont(QFont("Monospace", 6, QFont.Weight.Bold))
            mk.setBrush(QBrush(_C_OUTLET))
            mk.setPos(w - 28, _HEADER_H + 2)
            mk.setZValue(3)

        if is_free_inlet:
            mk = QGraphicsSimpleTextItem("IN", self)
            mk.setFont(QFont("Monospace", 6, QFont.Weight.Bold))
            mk.setBrush(QBrush(_C_INLET))
            mk.setPos(w - 18, total_h - cell_h + 2)
            mk.setZValue(3)

        # ── Ports: outlet at TOP, inlet at BOTTOM (TRACE convention) ─────── #
        if not hasattr(self, 'port_inlet'):
            self.port_inlet  = PortItem(PortSide.INLET,  self)
            self.port_outlet = PortItem(PortSide.OUTLET, self)

        self.port_outlet.setPos(w / 2, 0)        # outlet at top
        self.port_inlet.setPos(w / 2, total_h)   # inlet at bottom

    def refresh(self):
        """Rebuild visuals after data update and reposition connections."""
        self._build_visuals()
        self.setRotation(self.data.rotation_deg)
        for conn in self._connections:
            conn.update_path()

    def set_field_colors(self, colors: list):
        """Apply per-cell QColor list for results overlay and redraw."""
        self._field_colors = colors
        self._build_visuals()

    def clear_field_colors(self):
        """Remove results overlay and restore default cell colours."""
        self._field_colors = []
        self._build_visuals()

    def itemChange(self, change, value):
        if change == QGraphicsItem.GraphicsItemChange.ItemPositionHasChanged:
            for conn in self._connections:
                conn.update_path()
        return super().itemChange(change, value)

    def paint(self, painter, option, widget=None):
        if self.isSelected():
            self.setPen(QPen(_C_PIPE_SEL, 2))
        else:
            self.setPen(QPen(_C_PIPE_BORDER, 2))
        super().paint(painter, option, widget)


class ConnectionItem(QGraphicsPathItem):
    """
    Bezier curve connecting an outlet port of one pipe to an inlet port of another.
    - Double-click anywhere on the curve to open the pump / loss-coefficient dialog.
    - When a pump is enabled a small ⚙ badge is drawn at the curve midpoint.
    """

    _PUMP_R = 12   # pump badge radius

    def __init__(self,
                 src_pipe : PipeItem,
                 dst_pipe : PipeItem,
                 data     : ConnectionData | None = None):
        super().__init__()
        self.src_pipe  = src_pipe
        self.dst_pipe  = dst_pipe
        self.data      = data or ConnectionData()
        self._mid      = QPointF(0, 0)   # updated in update_path

        self.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIsSelectable)
        self.setZValue(0)
        self.setPen(QPen(_C_CONN, 2, Qt.PenStyle.SolidLine,
                         Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
        # Wider invisible hit area
        self.setAcceptHoverEvents(True)

        src_pipe._connections.append(self)
        dst_pipe._connections.append(self)
        src_pipe.refresh()
        dst_pipe.refresh()

        self.update_path()

    def update_path(self):
        p1 = self.src_pipe.port_outlet.scene_center()
        p2 = self.dst_pipe.port_inlet.scene_center()

        # Orthogonal routing: exit upward from outlet, step horizontal, enter downward into inlet
        # Gap ensures the connector leaves the pipe body before turning
        gap  = 20
        r    = 8   # corner rounding radius

        x1, y1 = p1.x(), p1.y()
        x2, y2 = p2.x(), p2.y()
        mid_y  = (y1 - gap + y2 + gap) / 2   # horizontal bridge y

        path = QPainterPath()
        path.moveTo(x1, y1)

        if abs(x2 - x1) < 1:
            # Pipes are directly above/below — straight vertical line
            path.lineTo(x2, y2)
        else:
            # Exit upward, bridge horizontal, enter downward — rounded corners
            turn1_y = mid_y
            turn2_y = mid_y
            sign_x  = 1 if x2 > x1 else -1

            # Segment 1: straight up to corner 1
            path.lineTo(x1, turn1_y + r)
            # Corner 1: arc curving from vertical to horizontal
            path.arcTo(
                x1 - r if x2 < x1 else x1,
                turn1_y,
                r, r,
                180 if x2 < x1 else 270,
                -90 if x2 < x1 else 90,
            )
            # Segment 2: horizontal bridge
            path.lineTo(x2 + (r if x2 < x1 else -r), turn2_y)
            # Corner 2: arc curving from horizontal to vertical
            path.arcTo(
                x2 - r if x2 > x1 else x2,
                turn2_y,
                r, r,
                90 if x2 > x1 else 0,
                -90 if x2 > x1 else 90,
            )
            # Segment 3: straight down to inlet
            path.lineTo(x2, y2)

        self.setPath(path)
        self._mid = path.pointAtPercent(0.5)

    def boundingRect(self):
        r = super().boundingRect()
        # Extend to include pump badge
        return r.adjusted(-self._PUMP_R - 2, -self._PUMP_R - 2,
                           self._PUMP_R + 2,  self._PUMP_R + 2)

    def paint(self, painter: QPainter, option, widget=None):
        sel = self.isSelected()
        pen = QPen(_C_CONN_SEL if sel else _C_CONN,
                   3 if sel else 2,
                   Qt.PenStyle.SolidLine,
                   Qt.PenCapStyle.RoundCap,
                   Qt.PenJoinStyle.RoundJoin)
        self.setPen(pen)
        super().paint(painter, option, widget)

        # Draw pump symbol at midpoint (ANSI schematic: circle + impeller triangle)
        if self.data.pump.enabled:
            r  = self._PUMP_R
            cx, cy = self._mid.x(), self._mid.y()
            dark = QColor("#1e1e2e")
            # Outer circle (body)
            painter.setBrush(QBrush(_C_PUMP))
            painter.setPen(QPen(dark, 1.5))
            painter.drawEllipse(QPointF(cx, cy), r, r)
            # Impeller triangle (pointing upward = flow going up from inlet to outlet)
            tri = QPainterPath()
            tri.moveTo(cx,           cy - r * 0.65)   # tip (top)
            tri.lineTo(cx + r * 0.6, cy + r * 0.45)   # bottom-right
            tri.lineTo(cx - r * 0.6, cy + r * 0.45)   # bottom-left
            tri.closeSubpath()
            painter.setBrush(QBrush(dark))
            painter.setPen(QPen(Qt.PenStyle.NoPen))
            painter.fillPath(tri, QBrush(dark))
            # Small "P" label to the right
            painter.setPen(QPen(_C_PUMP))
            painter.setFont(QFont("Monospace", 6, QFont.Weight.Bold))
            painter.drawText(QRectF(cx + r + 2, cy - 6, 12, 12),
                             Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, "P")

    def mouseDoubleClickEvent(self, event):
        dlg = PumpDialog(self.data)
        if dlg.exec():
            self.update()   # repaint badge
            # notify properties panel if this item is selected
            sc = self.scene()
            if sc and hasattr(sc, 'item_selected'):
                sc.item_selected.emit(self)
        event.accept()

    def remove_from_pipes(self):
        if self in self.src_pipe._connections:
            self.src_pipe._connections.remove(self)
            self.src_pipe.refresh()
        if self in self.dst_pipe._connections:
            self.dst_pipe._connections.remove(self)
            self.dst_pipe.refresh()


# --------------------------------------------------------------------------- #
# Pump dialog
# --------------------------------------------------------------------------- #

class PortBCDialog(QDialog):
    """
    Modal dialog to set boundary conditions for a free port (no connection).
    One tab per field (T, U, p_rgh, [k, epsilon if turbulent]).
    Each tab: BC type combo + scroll area with model-specific params.
    """

    def __init__(self, data: "PipeData", side: str,
                 is_turbulent: bool = False, parent=None):
        super().__init__(parent)
        side_label = "INLET" if side == PortSide.INLET else "OUTLET"
        self.setWindowTitle(f"Boundary Conditions — {data.name}  ({side_label})")
        self.setMinimumSize(440, 460)
        self.setWindowFlag(Qt.WindowType.Window)

        self._data   = data
        self._side   = side
        self._bc_src = data.inlet_bcs if side == PortSide.INLET else data.outlet_bcs

        lay = QVBoxLayout(self)
        lay.setSpacing(6)

        fields = ["T", "U", "p_rgh"] + (["k", "epsilon"] if is_turbulent else [])

        self._tabs       = QTabWidget()
        self._tab_states : dict = {}   # field → {type_combo, scroll, param_widgets}

        for field in fields:
            tab     = QWidget()
            tab_lay = QVBoxLayout(tab)

            type_row = QFormLayout()
            w_type   = QComboBox()
            w_type.addItems(list(_PORT_BC_SPECS[field].keys()))
            current  = self._bc_src.get(field, {}).get("type",
                        list(_PORT_BC_SPECS[field].keys())[0])
            if current in _PORT_BC_SPECS[field]:
                w_type.setCurrentText(current)
            type_row.addRow("Type:", w_type)
            tab_lay.addLayout(type_row)

            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setFrameShape(QFrame.Shape.StyledPanel)
            scroll.setMinimumHeight(200)
            tab_lay.addWidget(scroll)

            state: dict = {
                "type_combo":    w_type,
                "scroll":        scroll,
                "param_widgets": {},
            }
            self._tab_states[field] = state

            w_type.currentTextChanged.connect(
                lambda _, f=field, s=state: self._rebuild_field(f, s))
            self._rebuild_field(field, state)

            self._tabs.addTab(tab, field)

        lay.addWidget(self._tabs)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok |
            QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(self._apply)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _rebuild_field(self, field: str, state: dict):
        bc_type      = state["type_combo"].currentText()
        spec         = _PORT_BC_SPECS[field].get(bc_type, [])
        saved_params = self._bc_src.get(field, {}).get("params", {})

        state["param_widgets"] = {}
        container = QWidget()
        form      = QFormLayout(container)
        form.setContentsMargins(8, 8, 8, 8)

        if not spec:
            lbl = QLabel("No parameters required.")
            lbl.setStyleSheet("color: #7f849c; font-style: italic;")
            form.addRow(lbl)
        else:
            for pname, label, lo, hi, dec, pdefault in spec:
                sb = QDoubleSpinBox()
                sb.setRange(lo, hi)
                sb.setDecimals(dec)
                sb.setValue(saved_params.get(pname, pdefault))
                form.addRow(f"{label}:", sb)
                state["param_widgets"][pname] = sb

        state["scroll"].setWidget(container)

    def _apply(self):
        bc_dst = self._data.inlet_bcs if self._side == PortSide.INLET \
                 else self._data.outlet_bcs
        for field, state in self._tab_states.items():
            bc_type = state["type_combo"].currentText()
            params  = {pn: w.value() for pn, w in state["param_widgets"].items()}
            bc_dst[field] = {"type": bc_type, "params": params}
        self.accept()


# --------------------------------------------------------------------------- #

class PipeModelDialog(QDialog):
    """
    Modal dialog to choose a drag or heat-transfer model for a pipe.
    Follows the same pattern as PumpDialog (combo + scroll area).
    """

    def __init__(self, title: str,
                 data: "PipeData", model_attr: str, params_attr: str,
                 model_specs: dict, parent=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setMinimumSize(380, 380)
        self.setWindowFlag(Qt.WindowType.Window)

        self._data       = data
        self._model_attr = model_attr
        self._params_attr = params_attr
        self._model_specs = model_specs
        self._param_widgets: dict = {}

        lay = QVBoxLayout(self)
        lay.setSpacing(8)

        # Model type combo
        type_row = QFormLayout()
        self._w_type = QComboBox()
        self._w_type.addItems(list(model_specs.keys()))
        self._w_type.setCurrentText(getattr(data, model_attr))
        type_row.addRow("Model:", self._w_type)
        lay.addLayout(type_row)

        # Scroll area for model-specific params
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.Shape.StyledPanel)
        self._scroll.setMinimumHeight(200)
        lay.addWidget(self._scroll)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok |
            QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(self._apply)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

        self._rebuild_params()
        self._w_type.currentTextChanged.connect(lambda _: self._rebuild_params())

    def _rebuild_params(self):
        model = self._w_type.currentText()
        spec  = self._model_specs.get(model, [])
        saved = getattr(self._data, self._params_attr)

        self._param_widgets = {}
        container = QWidget()
        form      = QFormLayout(container)
        form.setContentsMargins(8, 8, 8, 8)

        if not spec:
            lbl = QLabel("No parameters for this model.")
            lbl.setStyleSheet("color: #7f849c; font-style: italic;")
            form.addRow(lbl)
        else:
            for pname, pdefault in spec:
                sb = QDoubleSpinBox()
                sb.setRange(-1e12, 1e12)
                sb.setDecimals(9)
                sb.setValue(saved.get(pname, pdefault))
                form.addRow(f"{pname}:", sb)
                self._param_widgets[pname] = sb

        self._scroll.setWidget(container)

    def _apply(self):
        model = self._w_type.currentText()
        setattr(self._data, self._model_attr, model)
        setattr(self._data, self._params_attr,
                {pn: w.value() for pn, w in self._param_widgets.items()})
        self.accept()


# --------------------------------------------------------------------------- #

class FluidDialog(QDialog):
    """
    Modal dialog to configure the thermophysical fluid model.
    Shows model-specific editable fields (follows PumpDialog style).
    Per-model params are preserved when switching between models.
    """

    def __init__(self, thermo_settings: dict, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Fluid / Thermophysical Properties")
        self.setMinimumSize(420, 480)
        self.setWindowFlag(Qt.WindowType.Window)

        # Work on a deep copy so Cancel truly cancels
        import copy
        self._settings = copy.deepcopy(thermo_settings)
        self.result_settings = thermo_settings   # will be replaced on OK
        self._param_widgets: dict = {}

        lay = QVBoxLayout(self)
        lay.setSpacing(8)

        # Fluid model combo
        type_row = QFormLayout()
        self._w_type = QComboBox()
        self._w_type.addItems(list(_THERMO_SPECS.keys()))
        self._w_type.setCurrentText(self._settings.get('model', 'SodiumConst'))
        type_row.addRow("Fluid model:", self._w_type)
        lay.addLayout(type_row)

        # Scroll area for model-specific fields
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.Shape.StyledPanel)
        self._scroll.setMinimumHeight(260)
        lay.addWidget(self._scroll)

        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok |
            QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(self._apply)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

        self._rebuild_params()
        self._w_type.currentTextChanged.connect(self._on_model_changed)

    def _on_model_changed(self, _):
        # Save current widget values into the working copy before rebuilding
        self._flush_current_to_settings()
        self._rebuild_params()

    def _flush_current_to_settings(self):
        model = self._w_type.currentText()
        if self._param_widgets:
            self._settings[model] = {pn: w.value() for pn, w in self._param_widgets.items()}

    def _rebuild_params(self):
        model = self._w_type.currentText()
        spec  = _THERMO_SPECS.get(model, [])
        saved = self._settings.get(model, _THERMO_DEFAULTS.get(model, {}))

        self._param_widgets = {}
        container = QWidget()
        form      = QFormLayout(container)
        form.setContentsMargins(8, 8, 8, 8)

        if not spec:
            info = {
                "SodiumPolynomial":
                    "Uses built-in EPFL Na polynomial correlations.\nNo user input required.",
                "WaterPolynomial":
                    "Uses built-in NIST water polynomial correlations.\nNo user input required.",
            }.get(model, "No parameters required.")
            lbl = QLabel(info)
            lbl.setStyleSheet("color: #7f849c; font-style: italic;")
            lbl.setWordWrap(True)
            form.addRow(lbl)
        else:
            for pname, label, lo, hi, dec, pdefault in spec:
                sb = QDoubleSpinBox()
                sb.setRange(lo, hi)
                sb.setDecimals(dec)
                sb.setValue(saved.get(pname, pdefault))
                form.addRow(f"{label}:", sb)
                self._param_widgets[pname] = sb

        self._scroll.setWidget(container)

    def _apply(self):
        self._flush_current_to_settings()
        self._settings['model'] = self._w_type.currentText()
        self.result_settings = self._settings
        self.accept()


# --------------------------------------------------------------------------- #

class PumpDialog(QDialog):
    """
    Modal dialog to configure the pump model on a connection.
    Opened by double-clicking a ConnectionItem.
    """

    def __init__(self, data: ConnectionData, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Connection / Pump Properties")
        self.setMinimumSize(420, 500)
        self.setWindowFlag(Qt.WindowType.Window)   # standalone, not child-clipped
        self.data = data
        p = data.pump

        lay = QVBoxLayout(self)
        lay.setSpacing(8)

        # ---- Loss coefficient -------------------------------------------- #
        lc_group = QGroupBox("Pressure loss")
        lc_form  = QFormLayout(lc_group)
        self._w_lc = QDoubleSpinBox()
        self._w_lc.setRange(0, 1e6); self._w_lc.setDecimals(4)
        self._w_lc.setSingleStep(0.1); self._w_lc.setValue(data.loss_coeff)
        lc_form.addRow("Loss coefficient:", self._w_lc)
        lay.addWidget(lc_group)

        # ---- Pump --------------------------------------------------------- #
        pump_group = QGroupBox("Pump model")
        pump_lay   = QVBoxLayout(pump_group)
        pump_lay.setSpacing(6)

        self._w_enable = QCheckBox("Enable pump on this connection")
        self._w_enable.setChecked(p.enabled)
        pump_lay.addWidget(self._w_enable)

        type_row = QFormLayout()
        self._w_type = QComboBox()
        self._w_type.addItems(["homologous", "polynomial"])
        self._w_type.setCurrentText(p.model_type)
        type_row.addRow("Model type:", self._w_type)
        pump_lay.addLayout(type_row)

        # Scroll area holds model-specific params (rebuilt on type change)
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.Shape.StyledPanel)
        self._scroll.setMinimumHeight(280)
        pump_lay.addWidget(self._scroll)

        lay.addWidget(pump_group)

        # ---- Buttons ------------------------------------------------------ #
        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok |
            QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(self._apply)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

        # Build initial params widget and wire up signals
        self._rebuild_params()
        self._w_type.currentTextChanged.connect(lambda _: self._rebuild_params())
        self._w_enable.toggled.connect(self._on_enable_toggled)

    # ---------------------------------------------------------------------- #

    def _make_dspin(self, lo, hi, dec, val) -> QDoubleSpinBox:
        w = QDoubleSpinBox()
        w.setRange(lo, hi); w.setDecimals(dec); w.setValue(val)
        return w

    def _rebuild_params(self):
        """Swap the scroll-area content for the selected model type."""
        p    = self.data.pump
        mtype = self._w_type.currentText()
        self._param_widgets: dict = {}   # attr → widget

        container = QWidget()
        form = QFormLayout(container)

        if mtype == "homologous":
            specs = [
                ("QR",      "Rated flow  QR [m³/s]",      1e-9, 1e4, 4, p.QR),
                ("HR",      "Rated head  HR [m]",          0,    1e5, 3, p.HR),
                ("omegaR",  "Rated speed  ωR [rad/s]",     0,    1e5, 2, p.omegaR),
                ("omega0",  "Initial speed  ω₀ [rad/s]",   0,    1e5, 2, p.omega0),
                ("inertia", "Rotational inertia [kg·m²]",  0,    1e9, 2, p.inertia),
                ("TR",      "Rated torque  TR [N·m]",      0,    1e9, 2, p.TR),
                ("rhoR",    "Rated density  ρR [kg/m³]",   0,    2e4, 2, p.rhoR),
            ]
            for attr, label, lo, hi, dec, val in specs:
                w = self._make_dspin(lo, hi, dec, val)
                form.addRow(label + ":", w)
                self._param_widgets[attr] = w

            # Trip sub-model
            sep = QLabel("── Trip model ──")
            sep.setStyleSheet("color: #7f849c; margin-top: 8px;")
            form.addRow(sep)

            self._w_trip = QComboBox()
            self._w_trip.addItems(["none", "time", "coded"])
            self._w_trip.setCurrentText(p.trip_type)
            form.addRow("Trip type:", self._w_trip)

            self._w_trip_time = self._make_dspin(0, 1e9, 2, p.trip_time)
            form.addRow("Trip time [s]:", self._w_trip_time)

            def _update_trip_vis(trip_type):
                self._w_trip_time.setVisible(trip_type == "time")
                form.labelForField(self._w_trip_time).setVisible(trip_type == "time")

            self._w_trip.currentTextChanged.connect(_update_trip_vis)
            _update_trip_vis(p.trip_type)

        else:  # polynomial
            note = QLabel("ΔP = (a₀ + a₁·ṁ + a₂·ṁ² + …)·ρ·|g|")
            note.setStyleSheet("color: #a6adc8; font-style: italic;")
            form.addRow(note)

            self._w_coeffs = QLineEdit(p.poly_coeffs)
            self._w_coeffs.setPlaceholderText("e.g.  1.2e4  -800  15")
            form.addRow("Coefficients:", self._w_coeffs)
            self._param_widgets["poly_coeffs"] = self._w_coeffs

            self._w_nom_speed = self._make_dspin(0, 1e6, 1, p.poly_nominal_speed)
            form.addRow("Nominal speed [rpm or rad/s]:", self._w_nom_speed)
            self._param_widgets["poly_nominal_speed"] = self._w_nom_speed

            speed_note = QLabel("Speed table (optional):  t0 N0; t1 N1; …")
            speed_note.setStyleSheet("color: #7f849c;")
            form.addRow(speed_note)

            self._w_speed_table = QLineEdit(p.poly_speed_table)
            self._w_speed_table.setPlaceholderText("e.g.  0 1500; 10 800; 20 0")
            form.addRow("Speed table:", self._w_speed_table)
            self._param_widgets["poly_speed_table"] = self._w_speed_table

        self._scroll.setWidget(container)
        self._on_enable_toggled(self._w_enable.isChecked())

    def _on_enable_toggled(self, enabled: bool):
        for w in self._param_widgets.values():
            w.setEnabled(enabled)
        if hasattr(self, '_w_trip'):
            self._w_trip.setEnabled(enabled)
            self._w_trip_time.setEnabled(enabled)

    def _apply(self):
        self.data.loss_coeff      = self._w_lc.value()
        p = self.data.pump
        p.enabled    = self._w_enable.isChecked()
        p.model_type = self._w_type.currentText()

        if p.model_type == "homologous":
            for attr in ("QR", "HR", "omegaR", "omega0", "inertia", "TR", "rhoR"):
                setattr(p, attr, self._param_widgets[attr].value())
            p.trip_type = self._w_trip.currentText()
            p.trip_time = self._w_trip_time.value()
        else:
            p.poly_coeffs        = self._w_coeffs.text().strip()
            p.poly_nominal_speed = self._w_nom_speed.value()
            p.poly_speed_table   = self._w_speed_table.text().strip()

        self.accept()


# --------------------------------------------------------------------------- #
# Canvas (scene + view)
# --------------------------------------------------------------------------- #

class NetworkScene(QGraphicsScene):
    """Scene hosting pipe and connection items."""

    item_selected = pyqtSignal(object)   # PipeItem | ConnectionItem | None

    def __init__(self):
        super().__init__()
        self.setBackgroundBrush(QBrush(_C_BG))
        self._pending_src_port: Optional["PortItem"] = None
        self._preview_line = None   # dashed line shown while wiring
        self.selectionChanged.connect(self._on_selection_changed)

    def _on_selection_changed(self):
        sel = self.selectedItems()
        if len(sel) == 1:
            self.item_selected.emit(sel[0])
        elif len(sel) == 0:
            self.item_selected.emit(None)

    # ---------------------------------------------------------------------- #
    # Adding items
    # ---------------------------------------------------------------------- #

    def add_pipe(self, x: float = 100, y: float = 100) -> PipeItem:
        data = PipeData()
        item = PipeItem(data, x, y)
        self.addItem(item)
        return item

    def add_connection(self, src: PipeItem, dst: PipeItem,
                       data: ConnectionData | None = None) -> ConnectionItem:
        conn = ConnectionItem(src, dst, data)
        self.addItem(conn)
        return conn

    def remove_selected(self):
        for item in list(self.selectedItems()):
            if isinstance(item, ConnectionItem):
                item.remove_from_pipes()
                self.removeItem(item)
            elif isinstance(item, PipeItem):
                # Remove all connections to/from this pipe
                for conn in list(item._connections):
                    conn.remove_from_pipes()
                    self.removeItem(conn)
                self.removeItem(item)

    def drawBackground(self, painter: QPainter, rect: QRectF):
        super().drawBackground(painter, rect)
        # Draw grid
        pen = QPen(_C_GRID, 0.5)
        painter.setPen(pen)
        grid = 40
        left   = int(rect.left())   - (int(rect.left())   % grid)
        top    = int(rect.top())    - (int(rect.top())    % grid)
        right  = int(rect.right())  + grid
        bottom = int(rect.bottom()) + grid
        for x in range(left, right, grid):
            painter.drawLine(x, int(rect.top()), x, int(rect.bottom()))
        for y in range(top, bottom, grid):
            painter.drawLine(int(rect.left()), y, int(rect.right()), y)

    # ---------------------------------------------------------------------- #
    # Wiring mode (click outlet → click inlet)
    # ---------------------------------------------------------------------- #

    def start_wiring(self, src_port: "PortItem"):
        print(f"[DBG] start_wiring: {src_port.side} of {src_port._pipe.data.name}")
        self._pending_src_port = src_port
        pen = QPen(_C_CONN, 1.5, Qt.PenStyle.DashLine)
        self._preview_line = self.addLine(0, 0, 0, 0, pen)
        self._preview_line.setZValue(10)

    def update_wiring_preview(self, scene_pos: QPointF):
        if self._preview_line and self._pending_src_port:
            src = self._pending_src_port.scene_center()
            self._preview_line.setLine(QLineF(src, scene_pos))

    def finish_wiring_to_port(self, dst_port: "PortItem") -> Optional[ConnectionItem]:
        """Finish a wiring connection when the user clicks on a destination port."""
        src = self._pending_src_port
        self._remove_preview()
        self._pending_src_port = None

        if src is None or dst_port is src or dst_port._pipe is src._pipe:
            return None

        # Resolve outlet → inlet regardless of click order
        if src.side == PortSide.OUTLET and dst_port.side == PortSide.INLET:
            outlet_pipe, inlet_pipe = src._pipe, dst_port._pipe
        elif src.side == PortSide.INLET and dst_port.side == PortSide.OUTLET:
            outlet_pipe, inlet_pipe = dst_port._pipe, src._pipe
        else:
            # Both same side — cancel
            return None

        return self.add_connection(outlet_pipe, inlet_pipe)

    def cancel_wiring(self):
        self._remove_preview()
        self._pending_src_port = None

    def _remove_preview(self):
        if self._preview_line:
            self.removeItem(self._preview_line)
            self._preview_line = None

    @property
    def is_wiring(self) -> bool:
        return self._pending_src_port is not None

    # ---------------------------------------------------------------------- #
    # Serialisation helpers (for script export)
    # ---------------------------------------------------------------------- #

    def all_pipes(self) -> list[PipeItem]:
        return [i for i in self.items() if isinstance(i, PipeItem)]

    def all_connections(self) -> list[ConnectionItem]:
        return [i for i in self.items() if isinstance(i, ConnectionItem)]


class NetworkView(QGraphicsView):
    """QGraphicsView with zoom, pan, and wiring interaction."""

    def __init__(self, scene: NetworkScene):
        super().__init__(scene)
        self.net_scene = scene
        self.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.setDragMode(QGraphicsView.DragMode.RubberBandDrag)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorViewCenter)
        self.setStyleSheet("background: transparent; border: none;")
        self._zoom = 1.0
        self._wiring_line = None  # temp line while wiring

    def wheelEvent(self, event):
        delta = event.angleDelta().y()
        factor = 1.15 if delta > 0 else 1 / 1.15
        self._zoom *= factor
        self._zoom = max(0.1, min(self._zoom, 8.0))
        self.resetTransform()
        self.scale(self._zoom, self._zoom)

    def mouseMoveEvent(self, event):
        if self.net_scene.is_wiring:
            self.net_scene.update_wiring_preview(self.mapToScene(event.pos()))
        super().mouseMoveEvent(event)

    def _port_near(self, scene_pos: QPointF, snap_r: float = 20.0) -> "PortItem | None":
        """Return the PortItem whose scene centre is within snap_r of scene_pos."""
        best, best_d = None, snap_r
        for item in self.net_scene.items():
            if isinstance(item, PortItem):
                c = item.scene_center()
                d = math.hypot(scene_pos.x() - c.x(), scene_pos.y() - c.y())
                if d < best_d:
                    best_d = d
                    best = item
        return best

    def mousePressEvent(self, event):
        if self.net_scene.is_wiring and event.button() == Qt.MouseButton.LeftButton:
            pos  = self.mapToScene(event.pos())
            port = self._port_near(pos)
            if port:
                self.net_scene.finish_wiring_to_port(port)
            else:
                self.net_scene.cancel_wiring()
            return   # always consume the event during wiring
        super().mousePressEvent(event)

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
            self.net_scene.remove_selected()
        elif event.key() == Qt.Key.Key_Escape:
            self.net_scene.cancel_wiring()
        else:
            super().keyPressEvent(event)


# --------------------------------------------------------------------------- #
# OpenFOAM field parser (for results visualisation)
# --------------------------------------------------------------------------- #

def _parse_of_field(filepath: str) -> "list[float]":
    """
    Parse an OpenFOAM field file and return a flat list of scalar values.

    Supports:
      - internalField uniform <value>
      - internalField nonuniform List<scalar>  N ( v0 v1 ... )
      - internalField nonuniform List<vector>  N ( (x y z) ... )  → returns |v|
    """
    try:
        with open(filepath, "r", errors="replace") as fh:
            text = fh.read()
    except OSError:
        return []

    import re as _re

    # Strip C++ comments
    text = _re.sub(r'//[^\n]*', '', text)
    text = _re.sub(r'/\*.*?\*/', '', text, flags=_re.DOTALL)

    m = _re.search(r'internalField\s+(.+?);', text, _re.DOTALL)
    if not m:
        return []

    body = m.group(1).strip()

    # uniform scalar
    mu = _re.match(r'uniform\s+([\-+0-9eE.]+)$', body)
    if mu:
        return [float(mu.group(1))]

    # nonuniform list
    mn = _re.match(r'nonuniform\s+List<(\w+)>', body)
    if not mn:
        return []

    kind = mn.group(1)  # 'scalar' or 'vector'
    # Find the parenthesised block — skip the count that sits before '('
    tail = body[mn.end():]
    paren_start = tail.find('(')
    paren_end   = tail.rfind(')')
    if paren_start == -1 or paren_end == -1:
        return []
    inner = tail[paren_start + 1 : paren_end]

    nums = _re.findall(r'[\-+]?[0-9]*\.?[0-9]+(?:[eE][\-+]?[0-9]+)?', inner)

    if kind == "scalar":
        return [float(v) for v in nums]
    elif kind == "vector":
        vals = [float(v) for v in nums]
        # groups of 3; return magnitude
        return [
            (vals[i]**2 + vals[i+1]**2 + vals[i+2]**2) ** 0.5
            for i in range(0, len(vals) - 2, 3)
        ]
    return []


def _field_to_colors(values: "list[float]",
                     vmin: float, vmax: float) -> "list[QColor]":
    """Map scalar values to QColor using the 'turbo' colormap."""
    if _HAS_MPL:
        import matplotlib.cm as _cm
        cmap = _cm.get_cmap("turbo")
        colors = []
        rng = vmax - vmin if vmax != vmin else 1.0
        for v in values:
            t = max(0.0, min(1.0, (v - vmin) / rng))
            r, g, b, _ = cmap(t)
            colors.append(QColor(int(r*255), int(g*255), int(b*255)))
        return colors
    else:
        # Fallback: hand-coded jet-like mapping
        colors = []
        rng = vmax - vmin if vmax != vmin else 1.0
        for v in values:
            t = max(0.0, min(1.0, (v - vmin) / rng))
            # 4-segment jet
            if t < 0.25:
                r, g, b = 0, t * 4, 1
            elif t < 0.5:
                r, g, b = 0, 1, 1 - (t - 0.25) * 4
            elif t < 0.75:
                r, g, b = (t - 0.5) * 4, 1, 0
            else:
                r, g, b = 1, 1 - (t - 0.75) * 4, 0
            colors.append(QColor(int(r*255), int(g*255), int(b*255)))
        return colors


# --------------------------------------------------------------------------- #
# Structure dialog
# --------------------------------------------------------------------------- #

class StructureDialog(QDialog):
    """
    Configure the porous-medium structure for a single pipe:
    set Dh + volumeFraction and choose drag / HT models.
    """

    def __init__(self, data: 'PipeData', parent=None):
        super().__init__(parent)
        import copy as _copy
        self._d = data
        self._drag_model   = data.drag_model
        self._drag_params  = _copy.deepcopy(data.drag_params)
        self._ht_model     = data.ht_model
        self._ht_params    = _copy.deepcopy(data.ht_params)
        self._power_model  = data.power_model
        self._power_params = _copy.deepcopy(data.power_params)

        self.setWindowTitle(f"Porous Structure — {data.name}")
        self.setMinimumWidth(380)
        self.setStyleSheet(
            f"background: {_C_PANEL_BG.name()}; color: {_C_PANEL_FG.name()};"
            "QLabel { color: #cdd6f4; }"
            "QDoubleSpinBox, QSpinBox {"
            "  background: #313244; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 2px 4px; }"
        )

        _spin_style = (
            "background: #313244; color: #cdd6f4;"
            "border: 1px solid #45475a; padding: 2px 4px;"
        )

        lay = QVBoxLayout(self)
        form = QFormLayout()
        form.setSpacing(8)
        lay.addLayout(form)

        # Dh
        self._w_dh = QDoubleSpinBox()
        self._w_dh.setRange(1e-6, 1e4); self._w_dh.setDecimals(6)
        self._w_dh.setValue(data.structure_dh)
        self._w_dh.setStyleSheet(_spin_style)
        form.addRow(QLabel("Hydraulic diameter Dh [m]:"), self._w_dh)

        # volumeFraction
        self._w_vf = QDoubleSpinBox()
        self._w_vf.setRange(0.0, 1.0); self._w_vf.setDecimals(4)
        self._w_vf.setSingleStep(0.05)
        self._w_vf.setValue(data.structure_vf)
        self._w_vf.setStyleSheet(_spin_style)
        form.addRow(QLabel("Volume fraction [-]:"), self._w_vf)

        # Drag model button
        self._drag_btn = QPushButton(f"⚙  {self._drag_model}")
        self._drag_btn.setStyleSheet(_BTN_DRAG_STYLE)
        self._drag_btn.clicked.connect(self._open_drag)
        form.addRow(QLabel("Drag model:"), self._drag_btn)

        # HT model button
        self._ht_btn = QPushButton(f"⚙  {self._ht_model}")
        self._ht_btn.setStyleSheet(_BTN_HT_STYLE)
        self._ht_btn.clicked.connect(self._open_ht)
        form.addRow(QLabel("HT model:"), self._ht_btn)

        # Power model button
        self._power_btn = QPushButton(f"⚡  {self._power_model}")
        self._power_btn.setStyleSheet(_BTN_POWER_STYLE)
        self._power_btn.clicked.connect(self._open_power)
        form.addRow(QLabel("Power model:"), self._power_btn)

        # Buttons
        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok |
            QDialogButtonBox.StandardButton.Cancel)
        btns.setStyleSheet(
            "QPushButton { background: #313244; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 4px 16px; }"
            "QPushButton:hover { background: #45475a; }")
        btns.accepted.connect(self._apply)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    class _TmpData:
        pass

    def _open_drag(self):
        tmp = self._TmpData()
        tmp.drag_model  = self._drag_model
        tmp.drag_params = dict(self._drag_params)
        dlg = PipeModelDialog(
            f"Drag Model — {self._d.name}", tmp,
            "drag_model", "drag_params", _DRAG_MODELS, parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._drag_model  = tmp.drag_model
            self._drag_params = tmp.drag_params
            self._drag_btn.setText(f"⚙  {self._drag_model}")

    def _open_ht(self):
        tmp = self._TmpData()
        tmp.ht_model  = self._ht_model
        tmp.ht_params = dict(self._ht_params)
        dlg = PipeModelDialog(
            f"Heat Transfer Model — {self._d.name}", tmp,
            "ht_model", "ht_params", _HT_MODELS, parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._ht_model  = tmp.ht_model
            self._ht_params = tmp.ht_params
            self._ht_btn.setText(f"⚙  {self._ht_model}")

    def _open_power(self):
        tmp = self._TmpData()
        tmp.power_model  = self._power_model
        tmp.power_params = dict(self._power_params)
        dlg = PipeModelDialog(
            f"Power Model — {self._d.name}", tmp,
            "power_model", "power_params", _POWER_MODELS, parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._power_model  = tmp.power_model
            self._power_params = tmp.power_params
            self._power_btn.setText(f"⚡  {self._power_model}")

    def _apply(self):
        self._d.structure_dh   = self._w_dh.value()
        self._d.structure_vf   = self._w_vf.value()
        self._d.drag_model     = self._drag_model
        self._d.drag_params    = self._drag_params
        self._d.ht_model       = self._ht_model
        self._d.ht_params      = self._ht_params
        self._d.power_model    = self._power_model
        self._d.power_params   = self._power_params
        self.accept()


# --------------------------------------------------------------------------- #
# Properties panel
# --------------------------------------------------------------------------- #

class PropertiesPanel(QWidget):
    """Right-side panel that edits the selected item's properties."""

    changed = pyqtSignal()

    def __init__(self):
        super().__init__()
        self._item = None
        self._building = False
        self.setMinimumWidth(260)
        self.setStyleSheet(f"background: {_C_PANEL_BG.name()}; color: {_C_PANEL_FG.name()};")

        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)

        self._title = QLabel("No selection")
        self._title.setStyleSheet("font-weight: bold; font-size: 13px; color: #cba6f7;")
        layout.addWidget(self._title)

        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setStyleSheet("border: none;")
        layout.addWidget(self._scroll)

        self._content = QWidget()
        self._scroll.setWidget(self._content)
        self._form = QFormLayout(self._content)
        self._form.setSpacing(6)

    def show_item(self, item):
        self._item = item
        self._rebuild()

    def _clear(self):
        while self._form.rowCount() > 0:
            self._form.removeRow(0)

    def _rebuild(self):
        self._building = True
        self._clear()

        if self._item is None:
            self._title.setText("No selection")
            self._building = False
            return

        if isinstance(self._item, PipeItem):
            self._title.setText("Pipe Properties")
            self._build_pipe_form(self._item.data)
        elif isinstance(self._item, ConnectionItem):
            self._title.setText("Connection Properties")
            self._build_connection_form(self._item.data)

        self._building = False

    # ---- Pipe form -------------------------------------------------------- #

    def _build_pipe_form(self, d: PipeData):
        def _add(label, widget):
            self._form.addRow(QLabel(label), widget)

        # Rotation — free angle spinbox + quick-step buttons
        rot_row = QHBoxLayout()
        rot_row.setSpacing(3)

        _btn_style = "background: #313244; color: #cdd6f4; border: 1px solid #45475a; padding: 1px 4px;"

        self._w_rot = QDoubleSpinBox()
        self._w_rot.setRange(-360.0, 360.0)
        self._w_rot.setDecimals(1)
        self._w_rot.setSingleStep(1.0)
        self._w_rot.setSuffix("°")
        self._w_rot.setValue(d.rotation_deg)
        self._w_rot.setFixedWidth(80)

        def _apply_rot(angle: float):
            angle = angle % 360
            d.rotation_deg = angle
            self._w_rot.blockSignals(True)
            self._w_rot.setValue(angle)
            self._w_rot.blockSignals(False)
            if self._item:
                self._item.setRotation(angle)
                for conn in self._item._connections:
                    conn.update_path()
            # Auto-sync direction from rotation (XZ plane: 0°=Z+, 90°=X+)
            if hasattr(self, '_dir_widgets'):
                rad = math.radians(angle)
                for axis, val in (
                    ("dir_x", round(math.sin(rad), 6)),
                    ("dir_y", 0.0),
                    ("dir_z", round(math.cos(rad), 6)),
                ):
                    self._dir_widgets[axis].setValue(val)  # triggers _pipe_changed

        self._w_rot.valueChanged.connect(_apply_rot)

        for label, delta in [("↺90", -90), ("↺15", -15), ("↻15", +15), ("↻90", +90)]:
            btn = QPushButton(label)
            btn.setFixedHeight(24); btn.setFixedWidth(36)
            btn.setStyleSheet(_btn_style)
            btn.clicked.connect(lambda _, dv=delta: _apply_rot(d.rotation_deg + dv))
            rot_row.addWidget(btn)

        rot_row.addWidget(self._w_rot)
        rot_widget = QWidget(); rot_widget.setLayout(rot_row)
        self._form.addRow(QLabel("Rotation:"), rot_widget)

        # Name
        w_name = QLineEdit(d.name)
        w_name.textChanged.connect(lambda v: self._pipe_changed(d, 'name', v))
        _add("Name:", w_name)

        # Length
        w_len = QDoubleSpinBox(); w_len.setRange(0.001, 1e6); w_len.setValue(d.length)
        w_len.setSingleStep(0.5)
        w_len.valueChanged.connect(lambda v: self._pipe_changed(d, 'length', v))
        _add("Length:", w_len)

        # Dh
        w_dh = QDoubleSpinBox(); w_dh.setRange(1e-6, 1e4); w_dh.setValue(d.dh)
        w_dh.setDecimals(4); w_dh.setSingleStep(0.05)
        w_dh.valueChanged.connect(lambda v: self._pipe_changed(d, 'dh', v))
        _add("Dh:", w_dh)

        # n
        w_n = QSpinBox(); w_n.setRange(1, 100000); w_n.setValue(d.n)
        w_n.valueChanged.connect(lambda v: self._pipe_changed(d, 'n', v))
        _add("n (cells):", w_n)

        # Direction — three spinboxes, auto-synced from rotation
        # Convention: 0° = vertical (Z+), 90° = horizontal (X+), in XZ plane (Y=0).
        dir_widgets: dict[str, QDoubleSpinBox] = {}
        for axis in ("dir_x", "dir_y", "dir_z"):
            w = QDoubleSpinBox(); w.setRange(-1e6, 1e6); w.setValue(getattr(d, axis))
            w.setSingleStep(0.1); w.setDecimals(3)
            w.valueChanged.connect(lambda v, a=axis: self._pipe_changed(d, a, v))
            dir_widgets[axis] = w
            _add(f"Direction {axis[-1].upper()}:", w)

        self._dir_widgets = dir_widgets   # stored so _apply_rot can reach it

        # Elbow radius
        w_elbow = QDoubleSpinBox(); w_elbow.setRange(0, 1e4); w_elbow.setValue(d.elbow_r)
        w_elbow.setSingleStep(0.1)
        w_elbow.valueChanged.connect(lambda v: self._pipe_changed(d, 'elbow_r', v))
        _add("Elbow radius:", w_elbow)

        # Origin (root pipe only — greyed out if connected)
        self._form.addRow(QLabel("── Origin (root pipe) ──"))
        for axis, attr in (("X", "orig_x"), ("Y", "orig_y"), ("Z", "orig_z")):
            w = QDoubleSpinBox(); w.setRange(-1e9, 1e9); w.setValue(getattr(d, attr))
            w.setSingleStep(1.0); w.setDecimals(3)
            w.valueChanged.connect(lambda v, a=attr: self._pipe_changed(d, a, v))
            _add(f"Origin {axis}:", w)

        # ---- Free-port BC buttons ------------------------------------------ #
        # Only shown for ports that have no connection attached.
        pipe_item = self._item
        conns     = pipe_item._connections if pipe_item else []
        has_in    = any(c.dst_pipe is pipe_item for c in conns)
        has_out   = any(c.src_pipe is pipe_item for c in conns)

        _BC_BTN = ("QPushButton { background: #313244; color: #89b4fa; "
                   "border: 1px solid #45475a; padding: 4px 6px; text-align: left; } "
                   "QPushButton:hover { background: #3d3f51; }")

        if not has_in:
            btn_in = QPushButton("⚙  Inlet BC  (free port)")
            btn_in.setStyleSheet(_BC_BTN)
            btn_in.clicked.connect(lambda: self._open_port_bc(d, PortSide.INLET))
            self._form.addRow(btn_in)

        if not has_out:
            btn_out = QPushButton("⚙  Outlet BC  (free port)")
            btn_out.setStyleSheet(_BC_BTN)
            btn_out.clicked.connect(lambda: self._open_port_bc(d, PortSide.OUTLET))
            self._form.addRow(btn_out)

        # ---- Porous structure button ------------------------------------- #
        def _struct_label():
            return (f"⚙  Structure  ·  Dh={d.structure_dh}  vf={d.structure_vf}  "
                    f"drag={d.drag_model}  ht={d.ht_model}  power={d.power_model}")

        struct_btn = QPushButton(_struct_label())
        struct_btn.setStyleSheet(_BTN_DRAG_STYLE)
        struct_btn.clicked.connect(
            lambda: self._open_structure_dialog(d, struct_btn, _struct_label))
        self._form.addRow(struct_btn)

    def _open_port_bc(self, d: PipeData, side: str):
        win     = self.window()
        is_turb = getattr(win, '_is_turbulent', False)
        dlg     = PortBCDialog(d, side, is_turb, parent=win)
        dlg.exec()

    def _open_structure_dialog(self, d: PipeData, btn: QPushButton, label_fn):
        dlg = StructureDialog(d, parent=self.window())
        if dlg.exec() == QDialog.DialogCode.Accepted:
            btn.setText(label_fn())
            self.changed.emit()

    def _open_model_dialog(self, title, data, model_attr, params_attr, specs, btn):
        dlg = PipeModelDialog(title, data, model_attr, params_attr, specs,
                              parent=self.window())
        if dlg.exec() == QDialog.DialogCode.Accepted:
            btn.setText(f"⚙  {getattr(data, model_attr)}")
            self.changed.emit()

    def _pipe_changed(self, d: PipeData, attr: str, value):
        if self._building:
            return
        setattr(d, attr, value)
        if self._item and isinstance(self._item, PipeItem):
            self._item.refresh()
        self.changed.emit()

    # ---- Connection form -------------------------------------------------- #

    def _build_connection_form(self, d: ConnectionData):
        def _add(label, widget):
            self._form.addRow(QLabel(label), widget)

        w_lc = QDoubleSpinBox(); w_lc.setRange(0, 1e6); w_lc.setValue(d.loss_coeff)
        w_lc.setDecimals(4); w_lc.setSingleStep(0.1)
        w_lc.valueChanged.connect(lambda v: setattr(d, 'loss_coeff', v) or self.changed.emit())
        _add("Loss coefficient:", w_lc)

        # Pump toggle (details only via double-click on the pump icon)
        w_pump = QCheckBox("Enable pump"); w_pump.setChecked(d.pump.enabled)
        w_pump.toggled.connect(lambda v: (setattr(d.pump, 'enabled', v),
                                          self._item.update_path() if self._item else None,
                                          self.changed.emit()))
        _add("Pump:", w_pump)


# --------------------------------------------------------------------------- #
# Script generator
# --------------------------------------------------------------------------- #

class ScriptGenerator:
    """
    Walks the scene graph, detects topology (T-junctions), assigns correct
    patch names, and produces a Python API script.
    """

    def __init__(self, scene: NetworkScene, isTurbulent: bool = False,
                 region: str = "fluid",
                 thermo_settings: Optional[dict] = None,
                 time_control: Optional[dict] = None):
        import copy as _copy
        self.scene           = scene
        self.isTurbulent     = isTurbulent
        self.region          = region
        self.thermo_settings = thermo_settings if thermo_settings is not None \
                               else {'model': 'SodiumConst', **_THERMO_DEFAULTS}
        self.time_control    = _copy.deepcopy(time_control) if time_control is not None \
                               else _copy.deepcopy(_TIME_CONTROL_DEFAULTS)

    # ------------------------------------------------------------------ #

    def generate(self) -> str:
        pipes       = self.scene.all_pipes()
        connections = self.scene.all_connections()

        if not pipes:
            return "# No pipes defined yet."

        # ---- Identify cycle back-edges first ----------------------------- #
        # Back-edges close loops; they must become explicit connect_pipes calls
        # rather than defining a pipe's originPosition.
        back_edges = self._find_back_edges(pipes, connections)

        # ---- Topological order on the DAG (back-edges removed) ----------- #
        ordered = self._topological_sort(pipes, connections, back_edges)

        # ---- Map: pipe → list of (connection, is_src) ------------------- #
        outgoing : dict[PipeItem, list[ConnectionItem]] = defaultdict(list)
        incoming : dict[PipeItem, list[ConnectionItem]] = defaultdict(list)
        for conn in connections:
            outgoing[conn.src_pipe].append(conn)
            incoming[conn.dst_pipe].append(conn)

        # ---- Assign patch names ----------------------------------------- #
        # outlet_name[conn], inlet_name[conn]
        outlet_name : dict[ConnectionItem, str] = {}
        inlet_name  : dict[ConnectionItem, str] = {}

        for pipe in ordered:
            outs = outgoing[pipe]
            ins  = incoming[pipe]

            if len(outs) > 1:
                # Split: all outlets get custom names  pipe{name}topipe{dst}_outletAMI
                for conn in outs:
                    outlet_name[conn] = f"{pipe.data.name}to{conn.dst_pipe.data.name}_outletAMI"
                    if conn not in inlet_name:
                        inlet_name[conn] = f"{conn.dst_pipe.data.name}_inletAMI"
            elif len(outs) == 1:
                conn = outs[0]
                outlet_name[conn] = f"{pipe.data.name}_outletAMI"
                if conn not in inlet_name:
                    inlet_name[conn] = f"{conn.dst_pipe.data.name}_inletAMI"

            if len(ins) > 1:
                # Merge: all inlets get custom names
                for conn in ins:
                    inlet_name[conn] = f"{pipe.data.name}from{conn.src_pipe.data.name}_inletAMI"
                    if conn not in outlet_name:
                        outlet_name[conn] = f"{conn.src_pipe.data.name}_outletAMI"

        # ---- First parent per pipe (for originPosition) ----------------- #
        # Rules:
        #   - Back-edges (cycle closures) are ALWAYS extra_conns — never define origin.
        #   - Among forward edges, the first arriving connection defines the pipe's
        #     originPosition; further ones are extra_conns (merge T-junctions).
        first_parent: dict[PipeItem, ConnectionItem] = {}
        extra_conns : list[ConnectionItem] = []
        for pipe in ordered:
            forward_ins = [c for c in incoming[pipe] if c not in back_edges]
            for i, conn in enumerate(forward_ins):
                if i == 0:
                    first_parent[pipe] = conn
                else:
                    extra_conns.append(conn)
            # All back-edges arriving at this pipe are extra connections
            for conn in incoming[pipe]:
                if conn in back_edges:
                    extra_conns.append(conn)

        # ---- Build script ------------------------------------------------ #
        lines = [
            "import foamForNuclear as ffn",
            "import foamForNuclear.mesh as mesh",
            "import foamForNuclear.porous_medium as porous",
            "import foamForNuclear.numerics as numerics",
            "",
            "ffn.allclean()",
            "",
            f"m = mesh.BlockMesh(region='{self.region}')",
            "",
            "# ── Pipes ──────────────────────────────────────────────────────",
        ]

        for pipe in ordered:
            d    = pipe.data
            name = d.name

            if pipe not in first_parent:
                # Root pipe — use the origin set in the properties panel
                origin = f"ffn.common.Vector({d.orig_x}, {d.orig_y}, {d.orig_z})"
                is_custom = False
                custom_args = ""
            else:
                conn   = first_parent[pipe]
                origin = conn.src_pipe.data.name
                # Custom names needed?
                oname  = outlet_name.get(conn)
                iname  = inlet_name.get(conn)
                auto_o = f"{conn.src_pipe.data.name}_outletAMI"
                auto_i = f"{name}_inletAMI"
                is_custom = (oname != auto_o) or (iname != auto_i)
                if is_custom:
                    # Only include non-default names
                    parts = [",\n    isCustomNames=True"]
                    if oname != auto_o:
                        parts.append(f",\n    outletCustomName='{oname}'")
                    if iname != auto_i:
                        parts.append(f",\n    inletCustomName='{iname}'")
                    custom_args = "".join(parts)
                else:
                    custom_args = ""

            lc_arg = f",\n    loss_coeff={first_parent[pipe].data.loss_coeff}" if pipe in first_parent else ""

            lines.append(
                f"{name} = m.add_pipe_1D_from_direction(\n"
                f"    name='{name}',\n"
                f"    originPosition={origin},\n"
                f"    direction=ffn.common.Vector({d.dir_x}, {d.dir_y}, {d.dir_z}),\n"
                f"    length={d.length},\n"
                f"    equivalentHydraulicDiameter={d.dh},\n"
                f"    n={d.n},\n"
                f"    elbowRadius={d.elbow_r},\n"
                f"    isAddBoundaryConditions=True"
                f"{custom_args}"
                f"{lc_arg},\n)"
            )
            lines.append("")

        if extra_conns:
            lines.append("# ── Extra connections (T-junctions / loop closures) ─────────────")
            for conn in extra_conns:
                src  = conn.src_pipe.data.name
                dst  = conn.dst_pipe.data.name
                oname = outlet_name.get(conn, f"{src}_outletAMI")
                iname = inlet_name.get(conn, f"{dst}_inletAMI")
                lc    = conn.data.loss_coeff
                # Simple loop closure with default names → connect_pipes
                if oname == f"{src}_outletAMI" and iname == f"{dst}_inletAMI":
                    lines.append(
                        f"m.connect_pipes(\n"
                        f"    {src},\n"
                        f"    {dst},\n"
                        f"    loss_coeff={lc},\n"
                        f")"
                    )
                else:
                    # T-junction or custom naming needed → connect_pipes_custom_names
                    lines.append(
                        f"m.connect_pipes_custom_names(\n"
                        f"    {src},\n"
                        f"    {dst},\n"
                        f"    customOutletName='{oname}',\n"
                        f"    customInletName='{iname}',\n"
                        f"    loss_coeff={lc},\n"
                        f")"
                    )
                lines.append("")

        # ---- Free ports (topology-based) --------------------------------- #
        free_inlet_pipes  = [p for p in ordered if not incoming[p]]
        free_outlet_pipes = [p for p in ordered if not outgoing[p]]

        # ---- External BC faces ------------------------------------------ #
        if free_inlet_pipes or free_outlet_pipes:
            lines.append("# ── External boundary faces ────────────────────────────────────")
        for pipe in free_inlet_pipes:
            d = pipe.data
            lines.append(
                f"_inlet_{d.name} = mesh.Face('inlet_{d.name}', boundaryType='patch')\n"
                f"_inlet_{d.name}.add_sub_face({d.name}.bottomFace())\n"
                f"m.faces.append(_inlet_{d.name})"
            )
            lines.append("")
        for pipe in free_outlet_pipes:
            d = pipe.data
            lines.append(
                f"_outlet_{d.name} = mesh.Face('outlet_{d.name}', boundaryType='patch')\n"
                f"_outlet_{d.name}.add_sub_face({d.name}.topFace())\n"
                f"m.faces.append(_outlet_{d.name})"
            )
            lines.append("")

        # ---- Export mesh ------------------------------------------------- #
        lines += [
            "# ── Mesh export ─────────────────────────────────────────────────",
            "m.export_to_openfoam()",
            "",
        ]

        # ---- BC generation (rich BC dicts from per-port settings) ------- #
        in_bc  = {}
        out_bc = {}
        for pipe in free_inlet_pipes:
            d   = pipe.data
            key = f"inlet_{d.name}"
            in_bc[key] = dict(d.inlet_bcs)
        for pipe in free_outlet_pipes:
            d   = pipe.data
            key = f"outlet_{d.name}"
            out_bc[key] = dict(d.outlet_bcs)

        # ---- Pump BCs ---------------------------------------------------- #
        pump_conns = [c for c in connections if c.data.pump.enabled]
        pump_bc_dict: dict = {}
        for conn in pump_conns:
            pname = outlet_name.get(conn, f"{conn.src_pipe.data.name}_outletAMI")
            p = conn.data.pump
            pump_bc_dict[pname] = {
                'model_type':         p.model_type,
                'QR':                 p.QR,
                'HR':                 p.HR,
                'omegaR':             p.omegaR,
                'omega0':             p.omega0,
                'inertia':            p.inertia,
                'TR':                 p.TR,
                'rhoR':               p.rhoR,
                'trip_type':          p.trip_type,
                'trip_time':          p.trip_time,
                'poly_coeffs':        p.poly_coeffs,
                'poly_nominal_speed': p.poly_nominal_speed,
                'poly_speed_table':   p.poly_speed_table,
            }

        lines.append("# ── Boundary conditions ────────────────────────────────────────")
        lines.append(f"# outputDir defaults to '0/{self.region}' (auto-derived from mesh region)")
        bc_args = [f"    isTurbulent={self.isTurbulent},"]
        if in_bc:
            bc_args.append(f"    inletBCs={repr(in_bc)},")
        if out_bc:
            bc_args.append(f"    outletBCs={repr(out_bc)},")
        if pump_bc_dict:
            bc_args.append(f"    pumpBCs={repr(pump_bc_dict)},")
        lines.append("m.generate_pipe_network_bc(\n" + "\n".join(bc_args) + "\n)")
        lines.append("")

        # ---- Solver setup ------------------------------------------------ #
        lines.append("# ── Solver setup ─────────────────────────────────────────────────")
        lines.append(f"thSolver = ffn.solvers.thermal_hydraulics.OnePhaseThermalHydraulicsSolver(")
        lines.append(f"    region='{self.region}',")
        lines.append(f"    removeBaffles=False,")
        lines.append(f"    mesh=m,")
        lines.append(f")")
        lines.append(f"thSolver.fluid.turbulenceProperties.simulationType = 'laminar'")
        lines.append("")

        # Thermophysical properties
        ts    = self.thermo_settings
        model = ts.get('model', 'SodiumConst')
        params = ts.get(model, {})

        # Generic thermo codegen driven by _THERMO_CTOR_PARAMS / _THERMO_SPECS
        base = "SodiumConst" if model == "Custom (constant)" else model
        ctor_p = _THERMO_CTOR_PARAMS.get(model, {})
        attr_p = {k: v for k, v in params.items() if k not in ctor_p}

        if not _THERMO_SPECS.get(model):
            # No user params (polynomial models) — bare instantiation
            lines.append(
                f"thSolver.fluid.thermophysicalProperties = ffn.thermo.{base}()")
        elif ctor_p and not attr_p:
            # All params are constructor args (e.g. WaterConst(T=...))
            ctor_args = ", ".join(f"{k}={params.get(k, v)}" for k, v in ctor_p.items())
            lines.append(
                f"thSolver.fluid.thermophysicalProperties = ffn.thermo.{base}({ctor_args})")
        else:
            # Instantiate (with any ctor args), then set attrs
            ctor_args = ", ".join(f"{k}={params.get(k, v)}" for k, v in ctor_p.items())
            lines.append(f"_thermo = ffn.thermo.{base}({ctor_args})")
            for k, v in attr_p.items():
                lines.append(f"_thermo.{k} = {v}")
            lines.append("thSolver.fluid.thermophysicalProperties = _thermo")
        lines.append("")

        # Porous structures — group pipes sharing the same geometry + power model
        struct_map: dict = {}
        for pipe in ordered:
            d = pipe.data
            key = (d.structure_dh, d.structure_vf,
                   d.power_model, tuple(sorted(d.power_params.items())))
            struct_map.setdefault(key, []).append(d.name)

        if struct_map:
            lines.append("# ── Porous structures ───────────────────────────────────────────")
            for idx, ((dh, vf, pm, pp), zones) in enumerate(struct_map.items()):
                vname = f"_struct{idx}"
                lines.append(
                    f"{vname} = porous.Structure(\n"
                    f"    zones={zones},\n"
                    f"    volumeFraction={vf},\n"
                    f"    Dh={dh}\n"
                    f")")
                if pm != "none":
                    pstr = ", ".join(f"{k}={v}" for k, v in pp)
                    lines.append(
                        f"{vname}.powerModel = porous.power_models.{pm}({pstr})")
                lines.append(f"thSolver.structures.append({vname})")
            lines.append("")

        # Drag models
        drag_map: dict = {}
        for pipe in ordered:
            d = pipe.data
            if d.drag_model != "none":
                key = (d.drag_model, tuple(sorted(d.drag_params.items())))
                drag_map.setdefault(key, []).append(d.name)

        if drag_map:
            lines.append("# ── Drag models ─────────────────────────────────────────────────")
            for (model, params), zones in drag_map.items():
                pstr = ", ".join(f"{k}={v}" for k, v in params)
                sep  = ", " if pstr else ""
                lines.append(
                    f"thSolver.fluid_structure.dragModels.append(\n"
                    f"    porous.drag.{model}({pstr}{sep}zones={zones})\n)")
            lines.append("")

        # Heat-transfer models
        ht_map: dict = {}
        for pipe in ordered:
            d = pipe.data
            if d.ht_model != "none":
                key = (d.ht_model, tuple(sorted(d.ht_params.items())))
                ht_map.setdefault(key, []).append(d.name)

        if ht_map:
            lines.append("# ── Heat transfer models ──────────────────────────────────────────")
            for (model, params), zones in ht_map.items():
                pstr = ", ".join(f"{k}={v}" for k, v in params)
                sep  = ", " if pstr else ""
                lines.append(
                    f"thSolver.fluid_structure.heatTransferModels.append(\n"
                    f"    porous.heat_transfer.{model}({pstr}{sep}zones={zones})\n)")
            lines.append("")

        # ---- fvSchemes (matches 1D_pipingNetwork tutorial) ---------------- #
        lines += [
            "# ── fvSchemes ─────────────────────────────────────────────────────",
            'thSolver.fvSchemes.d2dt2Schemes["default"]                       = "Euler"',
            'thSolver.fvSchemes.ddtSchemes["default"]                         = "Euler"',
            'thSolver.fvSchemes.gradSchemes["default"]                        = "Gauss linear"',
            'thSolver.fvSchemes.divSchemes["default"]                         = "none"',
            'thSolver.fvSchemes.divSchemes["div(phi,alpha)"]                  = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(phir,alpha)"]                 = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(phirb,alpha)"]                = "Gauss linear"',
            'thSolver.fvSchemes.divSchemes["div(rhoPhi,U)"]                   = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(rhoPhi,T)"]                   = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(rhoPhi,K)"]                   = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(phi,p)"]                      = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(phi,K)"]                      = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(phi,h)"]                      = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(phi,k)"]                      = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(((rho*nuEff)*dev2(T(grad(U)))))"] = "Gauss linear"',
            r'thSolver.fvSchemes.divSchemes[r"div\(phi.*,U.*\)"]              = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(alphaRhoPhi,U)"]             = "Gauss upwind"',
            'thSolver.fvSchemes.divSchemes["div(alphaRhoPhiNu,U)"]           = "Gauss linear"',
            'thSolver.fvSchemes.divSchemes["div(alphaRhoPhi,K)"]             = "Gauss upwind"',
            r'thSolver.fvSchemes.divSchemes[r"div\(alphaRhoPhi.*,k.*\)"]      = "Gauss upwind"',
            r'thSolver.fvSchemes.divSchemes[r"div\(alphaRhoPhi.*,epsilon.*\)"] = "Gauss upwind"',
            r'thSolver.fvSchemes.divSchemes[r"div\(alphaRhoPhi.*,(h|e).*\)"]  = "Gauss upwind"',
            'thSolver.fvSchemes.laplacianSchemes["default"]                   = "Gauss linear uncorrected"',
            'thSolver.fvSchemes.interpolationSchemes["default"]               = "linear"',
            'thSolver.fvSchemes.snGradSchemes["default"]                      = "uncorrected"',
            "",
        ]

        # ---- fvSolution (matches 1D_pipingNetwork tutorial) --------------- #
        lines += [
            "# ── fvSolution ────────────────────────────────────────────────────",
            "_sol = numerics.fvSolution()",
            "_p_solver = numerics.fvSolutionSolver(",
            "    solver='PBiCGStab', preconditioner='DIC', tolerance=1e-7, relTol=0)",
            "_sol.append('p_rgh',      _p_solver)",
            "_sol.append('p_rghFinal', _p_solver)",
            "_eh = numerics.fvSolutionSolver(",
            "    solver='smoothSolver', smoother='symGaussSeidel',",
            "    tolerance=1e-7, relTol=0, minIter=0)",
            "_sol.append('e', _eh)",
            "_sol.append('h', _eh)",
            '_sol.append(\'".*"\', numerics.fvSolutionSolver(',
            "    solver='PBiCGStab', preconditioner='diagonal',",
            "    tolerance=1e-7, relTol=0.001))",
            "thSolver.fvSolution = _sol",
            "thSolver.pimpleOptions.pMin = -1e6",
            'thSolver.add_relaxation_on_equation(\'"U|UFinal"\',         0.7)',
            'thSolver.add_relaxation_on_equation(\'"h|hFinal"\',         0.5)',
            'thSolver.add_relaxation_on_field(   \'"p_rgh|p_rghFinal"\', 0.3)',
            "",
        ]

        # ---- PIMPLE options (matches 1D_pipingNetwork tutorial) ----------- #
        lines += [
            "# ── PIMPLE options ────────────────────────────────────────────────",
            "thSolver.pimpleOptions.nCorrectors            = 4",
            "thSolver.pimpleOptions.nOuterCorrectors        = 4",
            'thSolver.pimpleOptions.momentumMode           = "cellCentered"',
            "thSolver.pimpleOptions.correctUntilConvergence = True",
            "",
        ]

        # ---- Case + controlDict ------------------------------------------ #
        tc = self.time_control
        start_lines = [f"settings.startFrom            = '{tc['startFrom']}'"]
        if tc['startFrom'] == 'startTime':
            start_lines.append(f"settings.startTime            = {tc['startTime']}")
        adaptive_lines = []
        if tc['adjustTimeStep']:
            adaptive_lines += [
                f"settings.maxCo                = {tc['maxCo']}",
                f"settings.maxDeltaT            = {tc['maxDeltaT']}",
            ]
        lines += [
            "# ── Case / controlDict ────────────────────────────────────────────",
            "model = ffn.Case()",
            "model.solvers.append(thSolver)",
            "",
            "settings = model.settings",
            "settings.application          = 'GeN-Foam'",
        ] + start_lines + [
            f"settings.endTime              = {tc['endTime']}",
            f"settings.deltaT               = {tc['deltaT']}",
            f"settings.adjustTimeStep       = {tc['adjustTimeStep']}",
        ] + adaptive_lines + [
            f"settings.writeControl         = '{tc['writeControl']}'",
            f"settings.writeInterval        = {tc['writeInterval']}",
            f"settings.purgeWrite           = {tc['purgeWrite']}",
            f"settings.writeFormat          = '{tc['writeFormat']}'",
            f"settings.writePrecision       = {tc['writePrecision']}",
            f"settings.writeCompression     = {tc['writeCompression']}",
            f"settings.timeFormat           = '{tc['timeFormat']}'",
            f"settings.timePrecision        = {tc['timePrecision']}",
            f"settings.runTimeModifiable    = {tc['runTimeModifiable']}",
            "",
            "model.export_to_openfoam()",
            "",
            "# ── Run ───────────────────────────────────────────────────────────",
            "ffn.run(case=model, is_preprocessing=True)",
        ]

        return "\n".join(lines)

    def generate_setup_only(self) -> str:
        """Same as generate() but stops after model.export_to_openfoam()
        (no ffn.run call).  Used by the GUI run-panel to set up case files
        before manually invoking blockMesh and the solver."""
        full = self.generate()
        # Strip the run section (everything from the Run comment onwards)
        marker = "# ── Run ──"
        idx = full.find(marker)
        if idx != -1:
            full = full[:idx].rstrip()
        return full

    # ------------------------------------------------------------------ #

    @staticmethod
    def _find_back_edges(pipes: list[PipeItem],
                         connections: list[ConnectionItem]) -> set[ConnectionItem]:
        """
        Iterative DFS to identify back-edges (connections that close cycles).
        A back-edge is one whose dst_pipe is already on the current DFS stack.

        DFS visits inlet-marked pipes first, then pipes near the top of the scene
        (low Y = visually upstream), so that the back-edge is the one pointing
        *back* to an inlet/root rather than the one leaving it.
        """
        adj: dict[PipeItem, list[ConnectionItem]] = defaultdict(list)
        for c in connections:
            adj[c.src_pipe].append(c)

        WHITE, GRAY, BLACK = 0, 1, 2
        color     = {p: WHITE for p in pipes}
        back_edges: set[ConnectionItem] = set()

        # Visit order: root pipes (no incoming) first, then by creation order
        has_incoming = {c.dst_pipe for c in connections}
        visit_order = sorted(pipes, key=lambda p: (
            0 if p not in has_incoming else 1,
            p.data.creation_idx,
        ))

        for start in visit_order:
            if color[start] != WHITE:
                continue
            # Iterative DFS: stack holds (pipe, iterator-over-its-edges)
            stack = [(start, iter(adj[start]))]
            color[start] = GRAY
            while stack:
                node, it = stack[-1]
                try:
                    conn = next(it)
                    dst  = conn.dst_pipe
                    if color[dst] == GRAY:
                        back_edges.add(conn)   # cycle closure
                    elif color[dst] == WHITE:
                        color[dst] = GRAY
                        stack.append((dst, iter(adj[dst])))
                except StopIteration:
                    color[node] = BLACK
                    stack.pop()

        return back_edges

    @staticmethod
    def _topological_sort(pipes: list[PipeItem],
                          connections: list[ConnectionItem],
                          back_edges: set[ConnectionItem]) -> list[PipeItem]:
        """Kahn's algorithm on the DAG (back-edges excluded)."""
        fwd = [c for c in connections if c not in back_edges]

        adj   : dict[PipeItem, set[PipeItem]] = defaultdict(set)
        in_deg: dict[PipeItem, int]            = {p: 0 for p in pipes}
        for c in fwd:
            if c.dst_pipe not in adj[c.src_pipe]:
                adj[c.src_pipe].add(c.dst_pipe)
                in_deg[c.dst_pipe] += 1

        fwd_has_incoming = {c.dst_pipe for c in fwd}
        queue  = sorted([p for p in pipes if in_deg[p] == 0],
                        key=lambda p: (
                            0 if p not in fwd_has_incoming else 1,
                            p.data.creation_idx,
                        ))
        result : list[PipeItem] = []
        while queue:
            node = queue.pop(0)
            result.append(node)
            for nb in sorted(adj[node], key=lambda p: (p.scenePos().y(), p.data.name)):
                in_deg[nb] -= 1
                if in_deg[nb] == 0:
                    queue.append(nb)

        # Safety: append any pipe not reached (disconnected sub-graphs)
        placed = set(result)
        for p in pipes:
            if p not in placed:
                result.append(p)
        return result


# --------------------------------------------------------------------------- #
# Script export dialog
# --------------------------------------------------------------------------- #

class ScriptDialog(QDialog):
    def __init__(self, script: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Generated Python Script")
        self.resize(750, 600)

        lay = QVBoxLayout(self)
        self._editor = QPlainTextEdit()
        self._editor.setFont(QFont("Monospace", 9))
        self._editor.setStyleSheet(
            "background: #1e1e2e; color: #cdd6f4; border: 1px solid #45475a;")
        self._editor.setPlainText(script)
        lay.addWidget(self._editor)

        btn_row = QHBoxLayout()
        btn_save = QPushButton("Save…")
        btn_save.clicked.connect(self._save)
        btn_copy = QPushButton("Copy to clipboard")
        btn_copy.clicked.connect(lambda: QApplication.clipboard().setText(
            self._editor.toPlainText()))
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.accept)
        btn_row.addWidget(btn_save)
        btn_row.addWidget(btn_copy)
        btn_row.addStretch()
        btn_row.addWidget(btn_close)
        lay.addLayout(btn_row)

    def _save(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save script", "mesh.py", "Python files (*.py)")
        if path:
            with open(path, 'w') as f:
                f.write(self._editor.toPlainText())


# --------------------------------------------------------------------------- #
# Time-control dialog
# --------------------------------------------------------------------------- #

class TimeControlDialog(QDialog):
    """
    Modal dialog exposing all commonly-used controlDict time settings.
    Combo boxes for choice fields; spin boxes for numeric fields.
    Dynamic rows (startTime value, maxCo/maxDeltaT) appear/disappear based
    on related combo selections.
    """

    def __init__(self, tc: dict, parent=None):
        super().__init__(parent)
        import copy as _copy
        self._tc = _copy.deepcopy(tc)   # working copy; written back on Accept
        self.setWindowTitle("Time Control")
        self.setMinimumWidth(420)
        self.setStyleSheet(
            f"background: {_C_PANEL_BG.name()}; color: {_C_PANEL_FG.name()};"
            "QLabel { color: #cdd6f4; }"
            "QComboBox, QDoubleSpinBox, QSpinBox {"
            "  background: #313244; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 2px 4px; }"
            "QComboBox::drop-down { border: none; }"
            "QComboBox QAbstractItemView { background: #313244; color: #cdd6f4; }"
        )

        outer = QVBoxLayout(self)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setStyleSheet("border: none;")
        outer.addWidget(scroll)

        container = QWidget()
        scroll.setWidget(container)
        self._form = QFormLayout(container)
        self._form.setSpacing(8)

        _spin_style = (
            "background: #313244; color: #cdd6f4;"
            "border: 1px solid #45475a; padding: 2px 4px;"
        )

        def _label(text):
            lbl = QLabel(text)
            lbl.setStyleSheet("color: #a6adc8;")
            return lbl

        def _combo(options, current_val):
            cb = QComboBox()
            cb.addItems(options)
            idx = cb.findText(str(current_val))
            if idx >= 0:
                cb.setCurrentIndex(idx)
            return cb

        def _dspin(lo, hi, decimals, val):
            w = QDoubleSpinBox()
            w.setRange(lo, hi); w.setDecimals(decimals); w.setValue(val)
            w.setStyleSheet(_spin_style)
            return w

        def _ispin(lo, hi, val):
            w = QSpinBox()
            w.setRange(lo, hi); w.setValue(val)
            w.setStyleSheet(_spin_style)
            return w

        # --- startFrom ---
        self._w_startFrom = _combo(
            ['latestTime', 'startTime', 'firstTime'], self._tc['startFrom'])
        self._form.addRow(_label("Start from:"), self._w_startFrom)

        # --- startTime (only shown when startFrom == startTime) ---
        self._row_startTime_label = _label("  Start time [s]:")
        self._w_startTime = _dspin(0, 1e12, 6, self._tc['startTime'])
        self._form.addRow(self._row_startTime_label, self._w_startTime)

        # --- endTime ---
        self._w_endTime = _dspin(0, 1e12, 3, self._tc['endTime'])
        self._form.addRow(_label("End time [s]:"), self._w_endTime)

        # --- deltaT ---
        self._w_deltaT = _dspin(1e-12, 1e6, 8, self._tc['deltaT'])
        self._form.addRow(_label("Δt [s]:"), self._w_deltaT)

        # --- adjustTimeStep ---
        self._w_adjustTS = _combo(['true', 'false'],
                                  'true' if self._tc['adjustTimeStep'] else 'false')
        self._form.addRow(_label("Adjust time step:"), self._w_adjustTS)

        # --- maxCo (only shown when adjustTimeStep == true) ---
        self._row_maxCo_label = _label("  Max Co [-]:")
        self._w_maxCo = _dspin(0, 1e6, 2, self._tc['maxCo'])
        self._form.addRow(self._row_maxCo_label, self._w_maxCo)

        # --- maxDeltaT (only shown when adjustTimeStep == true) ---
        self._row_maxDeltaT_label = _label("  Max Δt [s]:")
        self._w_maxDeltaT = _dspin(0, 1e9, 3, self._tc['maxDeltaT'])
        self._form.addRow(self._row_maxDeltaT_label, self._w_maxDeltaT)

        # --- writeControl ---
        self._w_writeControl = _combo(
            ['adjustableRunTime', 'runTime', 'timeStep', 'cpuTime', 'clockTime'],
            self._tc['writeControl'])
        self._form.addRow(_label("Write control:"), self._w_writeControl)

        # --- writeInterval ---
        self._w_writeInterval = _dspin(0, 1e12, 6, self._tc['writeInterval'])
        self._form.addRow(_label("Write interval:"), self._w_writeInterval)

        # --- purgeWrite ---
        self._w_purgeWrite = _ispin(0, 9999, self._tc['purgeWrite'])
        self._form.addRow(_label("Purge write:"), self._w_purgeWrite)

        # --- writeFormat ---
        self._w_writeFormat = _combo(['ascii', 'binary'], self._tc['writeFormat'])
        self._form.addRow(_label("Write format:"), self._w_writeFormat)

        # --- writePrecision ---
        self._w_writePrecision = _ispin(1, 20, self._tc['writePrecision'])
        self._form.addRow(_label("Write precision:"), self._w_writePrecision)

        # --- writeCompression ---
        self._w_writeCompression = _combo(
            ['off', 'on'],
            'on' if self._tc['writeCompression'] else 'off')
        self._form.addRow(_label("Write compression:"), self._w_writeCompression)

        # --- timeFormat ---
        self._w_timeFormat = _combo(
            ['general', 'fixed', 'scientific'], self._tc['timeFormat'])
        self._form.addRow(_label("Time format:"), self._w_timeFormat)

        # --- timePrecision ---
        self._w_timePrecision = _ispin(1, 20, self._tc['timePrecision'])
        self._form.addRow(_label("Time precision:"), self._w_timePrecision)

        # --- runTimeModifiable ---
        self._w_rtMod = _combo(
            ['true', 'false'],
            'true' if self._tc['runTimeModifiable'] else 'false')
        self._form.addRow(_label("Run-time modifiable:"), self._w_rtMod)

        # --- Buttons ---
        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok |
            QDialogButtonBox.StandardButton.Cancel)
        btns.setStyleSheet(
            "QPushButton { background: #313244; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 4px 16px; }"
            "QPushButton:hover { background: #45475a; }")
        btns.accepted.connect(self._apply)
        btns.rejected.connect(self.reject)
        outer.addWidget(btns)

        # --- Dynamic visibility ---
        self._update_startTime_visibility()
        self._update_adaptive_visibility()
        self._w_startFrom.currentTextChanged.connect(
            lambda _: self._update_startTime_visibility())
        self._w_adjustTS.currentTextChanged.connect(
            lambda _: self._update_adaptive_visibility())

    def _update_startTime_visibility(self):
        show = self._w_startFrom.currentText() == 'startTime'
        self._row_startTime_label.setVisible(show)
        self._w_startTime.setVisible(show)

    def _update_adaptive_visibility(self):
        show = self._w_adjustTS.currentText() == 'true'
        self._row_maxCo_label.setVisible(show)
        self._w_maxCo.setVisible(show)
        self._row_maxDeltaT_label.setVisible(show)
        self._w_maxDeltaT.setVisible(show)

    def _apply(self):
        self._tc['startFrom']         = self._w_startFrom.currentText()
        self._tc['startTime']         = self._w_startTime.value()
        self._tc['endTime']           = self._w_endTime.value()
        self._tc['deltaT']            = self._w_deltaT.value()
        self._tc['adjustTimeStep']    = self._w_adjustTS.currentText() == 'true'
        self._tc['maxCo']             = self._w_maxCo.value()
        self._tc['maxDeltaT']         = self._w_maxDeltaT.value()
        self._tc['writeControl']      = self._w_writeControl.currentText()
        self._tc['writeInterval']     = self._w_writeInterval.value()
        self._tc['purgeWrite']        = self._w_purgeWrite.value()
        self._tc['writeFormat']       = self._w_writeFormat.currentText()
        self._tc['writePrecision']    = self._w_writePrecision.value()
        self._tc['writeCompression']  = self._w_writeCompression.currentText() == 'on'
        self._tc['timeFormat']        = self._w_timeFormat.currentText()
        self._tc['timePrecision']     = self._w_timePrecision.value()
        self._tc['runTimeModifiable'] = self._w_rtMod.currentText() == 'true'
        self.accept()

    @property
    def time_control(self) -> dict:
        return self._tc


# --------------------------------------------------------------------------- #
# Background process runner (QThread)
# --------------------------------------------------------------------------- #

class ProcessRunner(QThread):
    """Runs a subprocess in a background thread and emits each output line."""
    line_received = pyqtSignal(str)
    finished      = pyqtSignal(int)   # return code

    def __init__(self, cmd: list[str], cwd: str = '.'):
        super().__init__()
        self._cmd  = cmd
        self._cwd  = cwd
        self._proc = None

    def run(self):
        try:
            self._proc = subprocess.Popen(
                self._cmd,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, cwd=self._cwd, bufsize=1,
            )
            for line in iter(self._proc.stdout.readline, ''):
                self.line_received.emit(line.rstrip('\n'))
            self._proc.wait()
            self.finished.emit(self._proc.returncode)
        except Exception as exc:
            self.line_received.emit(f'[RUNNER ERROR] {exc}')
            self.finished.emit(-1)

    def stop(self):
        if self._proc and self._proc.poll() is None:
            self._proc.terminate()


# --------------------------------------------------------------------------- #
# Run dialog
# --------------------------------------------------------------------------- #

_RESID_RE = re.compile(
    r'Solving for (\w+),\s+Initial residual = ([0-9][0-9.eE+\-]*)'
)
_TIME_RE = re.compile(r'^Time = ([0-9][0-9.eE+\-]*)$')


class RunDialog(QDialog):
    """
    Non-modal window for setting up and running a case directly from the GUI.

    Steps
    -----
    1. "⚙ Setup & Mesh" — writes _ffn_setup.py, runs it (exports case files),
       then runs blockMesh -region <region>.
    2. "▶ Run Solver"   — runs GeN-Foam, streams output, and live-plots
       residuals.
    """

    def __init__(self, scene, is_turbulent: bool, region: str,
                 thermo_settings: dict, time_control: dict, parent=None):
        super().__init__(parent)
        import copy as _copy
        self._scene          = scene
        self._is_turbulent   = is_turbulent
        self._region         = region
        self._thermo_settings = thermo_settings
        self._time_control   = _copy.deepcopy(time_control)
        self._runner: Optional[ProcessRunner] = None
        self._state  = 'idle'      # idle | setup | meshed | running | done

        # Residual data: field → [values]
        self._resid_data: dict[str, list[float]] = {}
        self._times:      list[float]             = []
        self._cur_time    = None
        self._lines:      dict[str, object]       = {}   # field → Line2D
        self._plot_dirty  = False                        # pending redraw?

        self.setWindowTitle('foamForNuclear — Run Case')
        self.resize(1100, 650)
        self.setWindowFlag(Qt.WindowType.Window)          # own taskbar entry
        self.setStyleSheet(
            f'background: {_C_BG.name()}; color: {_C_PANEL_FG.name()};'
        )

        # ---- Layout ---------------------------------------------------- #
        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(4)

        # Button bar
        btn_bar = QHBoxLayout()
        _bs = (
            'QPushButton { background:#313244; color:#cdd6f4;'
            '  border:1px solid #45475a; padding:5px 14px; }'
            'QPushButton:hover  { background:#45475a; }'
            'QPushButton:disabled { color:#585b70; }'
        )
        self._btn_setup  = QPushButton('⚙  Setup & Mesh')
        self._btn_run    = QPushButton('▶  Run Solver')
        self._btn_stop   = QPushButton('⏹  Stop')
        self._btn_clear  = QPushButton('🗑  Clear')
        for b in (self._btn_setup, self._btn_run,
                  self._btn_stop, self._btn_clear):
            b.setStyleSheet(_bs)
            btn_bar.addWidget(b)
        btn_bar.addStretch()
        self._status_lbl = QLabel('Idle')
        self._status_lbl.setStyleSheet('color: #a6adc8; padding: 0 8px;')
        btn_bar.addWidget(self._status_lbl)
        root.addLayout(btn_bar)

        # Splitter: console | residuals
        splitter = QSplitter(Qt.Orientation.Horizontal)
        root.addWidget(splitter)

        # Console
        self._console = QPlainTextEdit()
        self._console.setReadOnly(True)
        self._console.setFont(QFont('Monospace', 9))
        self._console.setStyleSheet(
            'background:#1e1e2e; color:#cdd6f4; border:1px solid #313244;')
        self._console.setMaximumBlockCount(20000)
        splitter.addWidget(self._console)

        # Residuals pane
        resid_widget = QWidget()
        resid_layout = QVBoxLayout(resid_widget)
        resid_layout.setContentsMargins(0, 0, 0, 0)
        resid_layout.setSpacing(2)
        if _HAS_MPL:
            self._fig = Figure(
                facecolor='#1e1e2e', tight_layout=True)
            self._ax  = self._fig.add_subplot(111)
            self._canvas = FigureCanvas(self._fig)
            self._canvas.setStyleSheet('background:#1e1e2e;')
            self._setup_axes()
            resid_layout.addWidget(self._canvas)
        else:
            lbl = QLabel('matplotlib not available\nresiduals disabled')
            lbl.setAlignment(Qt.AlignmentFlag.AlignCenter)
            lbl.setStyleSheet('color:#585b70;')
            resid_layout.addWidget(lbl)
            self._canvas = None
        splitter.addWidget(resid_widget)
        splitter.setSizes([600, 480])

        # ---- Connections ----------------------------------------------- #
        self._btn_setup.clicked.connect(self._run_setup)
        self._btn_run.clicked.connect(self._run_solver)
        self._btn_stop.clicked.connect(self._stop)
        self._btn_clear.clicked.connect(self._clear)
        self._set_state('idle')

        # Timer-based plot refresh — redraws at most once per second
        self._plot_timer = QTimer(self)
        self._plot_timer.setInterval(1000)
        self._plot_timer.timeout.connect(self._flush_plot)
        self._plot_timer.start()

    # ------------------------------------------------------------------ #
    # State management
    # ------------------------------------------------------------------ #

    def _set_state(self, state: str):
        self._state = state
        busy = state in ('setup', 'running')
        self._btn_setup.setEnabled(state in ('idle', 'meshed', 'done'))
        self._btn_run.setEnabled(state == 'meshed')
        self._btn_stop.setEnabled(busy)
        labels = {
            'idle':    'Idle',
            'setup':   'Setting up case & meshing…',
            'meshed':  'Mesh OK — ready to run',
            'running': 'Solver running…',
            'done':    'Done',
            'failed':  'Failed — see console',
        }
        colour = {
            'meshed': '#a6e3a1', 'done': '#a6e3a1',
            'failed': '#f38ba8', 'running': '#89b4fa',
        }.get(state, '#a6adc8')
        self._status_lbl.setText(labels.get(state, state))
        self._status_lbl.setStyleSheet(f'color:{colour}; padding:0 8px;')

    # ------------------------------------------------------------------ #
    # Console helpers
    # ------------------------------------------------------------------ #

    def _log(self, text: str, colour: Optional[str] = None):
        colour = colour or '#cdd6f4'
        self._console.appendHtml(
            f'<span style="color:{colour};">'
            f'{text.replace("&","&amp;").replace("<","&lt;")}</span>'
        )

    def _on_line(self, line: str):
        # Colour-code common patterns
        lo = line.lower()
        if 'error' in lo or 'fatal' in lo or 'abort' in lo:
            colour = '#f38ba8'
        elif 'warning' in lo or 'warn' in lo:
            colour = '#fab387'
        elif line.startswith('Time =') or 'Courant' in line:
            colour = '#89b4fa'
        elif 'GAMG' in line or 'smoothSolver' in line or \
             'Solving for' in line:
            colour = '#a6e3a1'
        else:
            colour = '#cdd6f4'
        self._log(line, colour)
        self._parse_residual(line)

    # ------------------------------------------------------------------ #
    # Residual parsing and plotting
    # ------------------------------------------------------------------ #

    def _setup_axes(self):
        ax = self._ax
        ax.set_facecolor('#181825')
        ax.tick_params(colors='#a6adc8', labelsize=8)
        for spine in ax.spines.values():
            spine.set_edgecolor('#45475a')
        ax.set_xlabel('Time', color='#a6adc8', fontsize=9)
        ax.set_ylabel('Initial residual', color='#a6adc8', fontsize=9)
        ax.set_yscale('log')
        ax.grid(True, color='#313244', linewidth=0.5, linestyle='--')
        ax.set_title('Residuals', color='#cdd6f4', fontsize=10)

    _FIELD_COLOURS = [
        '#89b4fa', '#f38ba8', '#a6e3a1', '#fab387',
        '#cba6f7', '#89dceb', '#f9e2af', '#eba0ac',
    ]

    def _parse_residual(self, line: str):
        if not _HAS_MPL:
            return
        m_t = _TIME_RE.match(line.strip())
        if m_t:
            self._cur_time = float(m_t.group(1))
            if not self._times or self._cur_time != self._times[-1]:
                self._times.append(self._cur_time)
            return
        m_r = _RESID_RE.search(line)
        if m_r and self._cur_time is not None:
            field = m_r.group(1)
            val   = float(m_r.group(2))
            if field not in self._resid_data:
                self._resid_data[field] = []
            self._resid_data[field].append(val)
            self._plot_dirty = True   # flag only — timer does the redraw

    def _flush_plot(self):
        """Called by QTimer every second. Only redraws if new data arrived."""
        if not _HAS_MPL or not self._plot_dirty or not self._resid_data:
            return
        self._plot_dirty = False
        colours = self._FIELD_COLOURS
        for i, (field, vals) in enumerate(self._resid_data.items()):
            col = colours[i % len(colours)]
            xs  = list(range(len(vals)))
            if field in self._lines:
                # Update existing line — no axes clear needed
                self._lines[field].set_data(xs, vals)
            else:
                line, = self._ax.plot(xs, vals, color=col, linewidth=1.2,
                                      label=field, marker='', alpha=0.9)
                self._lines[field] = line
        # Rescale and refresh legend only when lines changed
        self._ax.relim()
        self._ax.autoscale_view()
        self._ax.legend(
            fontsize=8, facecolor='#181825', edgecolor='#45475a',
            labelcolor='#cdd6f4')
        try:
            self._canvas.draw_idle()
        except Exception:
            pass

    # ------------------------------------------------------------------ #
    # Setup & Mesh step
    # ------------------------------------------------------------------ #

    def _run_setup(self):
        self._resid_data.clear()
        self._lines.clear()
        self._times.clear()
        self._cur_time = None
        self._plot_dirty = False
        if _HAS_MPL:
            self._ax.clear()
            self._setup_axes()
            self._canvas.draw_idle()

        gen = ScriptGenerator(
            self._scene, self._is_turbulent, self._region,
            thermo_settings=self._thermo_settings,
            time_control=self._time_control,
        )
        setup_script = gen.generate_setup_only()

        # Write setup script to cwd
        script_path = os.path.abspath('_ffn_setup.py')
        try:
            with open(script_path, 'w') as f:
                f.write(setup_script)
        except OSError as e:
            self._log(f'[ERROR] Cannot write setup script: {e}', '#f38ba8')
            self._set_state('failed')
            return

        self._log(f'=== Setup script written to {script_path} ===', '#89b4fa')
        self._set_state('setup')
        self._phase = 'python'   # next: python → blockMesh

        self._runner = ProcessRunner([sys.executable, script_path],
                                     cwd=os.getcwd())
        self._runner.line_received.connect(self._on_line)
        self._runner.finished.connect(self._on_setup_python_done)
        self._runner.start()

    def _on_setup_python_done(self, rc: int):
        if rc != 0:
            self._log(f'[ERROR] Setup script exited with code {rc}', '#f38ba8')
            self._set_state('failed')
            return
        self._log('=== Python setup OK — running blockMesh ===', '#89b4fa')
        self._runner = ProcessRunner(
            ['blockMesh', '-region', self._region],
            cwd=os.getcwd())
        self._runner.line_received.connect(self._on_line)
        self._runner.finished.connect(self._on_blockmesh_done)
        self._runner.start()

    def _on_blockmesh_done(self, rc: int):
        if rc != 0:
            self._log(f'[ERROR] blockMesh exited with code {rc}', '#f38ba8')
            self._set_state('failed')
        else:
            self._log('=== blockMesh OK ===', '#a6e3a1')
            self._set_state('meshed')

    # ------------------------------------------------------------------ #
    # Solver step
    # ------------------------------------------------------------------ #

    def _run_solver(self):
        self._resid_data.clear()
        self._lines.clear()
        self._times.clear()
        self._cur_time = None
        self._plot_dirty = False
        if _HAS_MPL:
            self._ax.clear()
            self._setup_axes()
            self._canvas.draw_idle()

        self._log('=== Starting GeN-Foam ===', '#89b4fa')
        self._set_state('running')
        self._runner = ProcessRunner(['GeN-Foam'], cwd=os.getcwd())
        self._runner.line_received.connect(self._on_line)
        self._runner.finished.connect(self._on_solver_done)
        self._runner.start()

    def _on_solver_done(self, rc: int):
        if rc != 0:
            self._log(f'[ERROR] GeN-Foam exited with code {rc}', '#f38ba8')
            self._set_state('failed')
        else:
            self._log('=== GeN-Foam finished ===', '#a6e3a1')
            self._set_state('done')

    # ------------------------------------------------------------------ #
    # Stop / clear
    # ------------------------------------------------------------------ #

    def _stop(self):
        if self._runner and self._runner.isRunning():
            self._runner.stop()
            self._log('[Stopped by user]', '#fab387')
        self._set_state('idle')

    def _clear(self):
        self._console.clear()
        self._resid_data.clear()
        self._lines.clear()
        self._times.clear()
        self._cur_time = None
        self._plot_dirty = False
        if _HAS_MPL:
            self._ax.clear()
            self._setup_axes()
            self._canvas.draw_idle()

    def closeEvent(self, event):
        self._stop()
        super().closeEvent(event)


# --------------------------------------------------------------------------- #
# Results visualisation dialog
# --------------------------------------------------------------------------- #

class ResultsDialog(QDialog):
    """
    Non-modal window for viewing OpenFOAM field results on the pipe canvas.

    - Scans the case directory for time folders
    - Reads internalField from <time>/<region>/<field>
    - Maps cells to pipes (by creation_idx order, same as codegen)
    - Colours each pipe cell with a turbo rainbow colourmap
    - Shows a matplotlib colorbar
    """

    def __init__(self, editor: "PipeNetworkEditor", case_dir: str = "", parent=None):
        super().__init__(parent, Qt.WindowType.Window)
        self.setWindowTitle("Results Viewer")
        self.resize(500, 340)
        self._editor = editor
        self.setStyleSheet(
            f"background: {_C_PANEL_BG.name()}; color: {_C_PANEL_FG.name()};"
            "QLabel { color: #cdd6f4; }"
            "QLineEdit, QComboBox {"
            "  background: #313244; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 2px 6px; }"
            "QComboBox::drop-down { border: none; }"
        )
        _spin_btn = (
            "QPushButton { background: #313244; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 4px 12px; }"
            "QPushButton:hover { background: #45475a; }"
        )

        lay = QVBoxLayout(self)
        form = QFormLayout()
        form.setSpacing(8)
        lay.addLayout(form)

        # Case directory
        dir_row = QHBoxLayout()
        self._dir_edit = QLineEdit(case_dir)
        self._dir_edit.setPlaceholderText("Path to OpenFOAM case directory")
        browse_btn = QPushButton("Browse…")
        browse_btn.setStyleSheet(_spin_btn)
        browse_btn.clicked.connect(self._browse_dir)
        dir_row.addWidget(self._dir_edit, 1)
        dir_row.addWidget(browse_btn)
        form.addRow(QLabel("Case directory:"), dir_row)

        # Time step
        self._time_combo = QComboBox()
        form.addRow(QLabel("Time step:"), self._time_combo)

        # Field
        self._field_combo = QComboBox()
        self._field_combo.addItems(["T", "p_rgh", "U_mag", "k", "epsilon"])
        form.addRow(QLabel("Field:"), self._field_combo)

        # Region (read-only, taken from editor)
        self._region_lbl = QLabel(editor._region)
        form.addRow(QLabel("Region:"), self._region_lbl)

        # Buttons
        btn_row = QHBoxLayout()
        scan_btn = QPushButton("🔍  Scan times")
        scan_btn.setStyleSheet(_spin_btn)
        scan_btn.clicked.connect(self._scan_times)

        apply_btn = QPushButton("🎨  Apply")
        apply_btn.setStyleSheet(
            "QPushButton { background: #1e6e2e; color: #cdd6f4;"
            "  border: 1px solid #45475a; padding: 4px 12px; }"
            "QPushButton:hover { background: #2a8a3e; }"
        )
        apply_btn.clicked.connect(self._apply)

        clear_btn = QPushButton("✖  Clear")
        clear_btn.setStyleSheet(_spin_btn)
        clear_btn.clicked.connect(self._clear)

        btn_row.addWidget(scan_btn)
        btn_row.addStretch()
        btn_row.addWidget(apply_btn)
        btn_row.addWidget(clear_btn)
        lay.addLayout(btn_row)

        # Colorbar (matplotlib) — only when _HAS_MPL
        if _HAS_MPL:
            self._cb_fig = Figure(figsize=(5, 0.45), facecolor="#181825")
            self._cb_ax  = self._cb_fig.add_axes([0.03, 0.4, 0.94, 0.5])
            self._cb_canvas = FigureCanvas(self._cb_fig)
            self._cb_canvas.setFixedHeight(60)
            self._cb_canvas.setStyleSheet("background: #181825;")
            lay.addWidget(self._cb_canvas)
            self._draw_colorbar(0.0, 1.0, "—")

        self._status = QLabel("")
        self._status.setStyleSheet("color: #7f849c; font-size: 10px;")
        lay.addWidget(self._status)

        # Auto-scan if case_dir given
        if case_dir:
            self._scan_times()

    # ------------------------------------------------------------------ #

    def _browse_dir(self):
        d = QFileDialog.getExistingDirectory(self, "Select case directory",
                                             self._dir_edit.text())
        if d:
            self._dir_edit.setText(d)
            self._scan_times()

    def _scan_times(self):
        import os as _os
        case = self._dir_edit.text().strip()
        self._time_combo.clear()
        if not case or not _os.path.isdir(case):
            self._status.setText("Directory not found.")
            return
        times = []
        for entry in _os.listdir(case):
            try:
                float(entry)
                region = self._editor._region
                # Must contain the region subdir with at least one field file
                if _os.path.isdir(_os.path.join(case, entry, region)):
                    times.append(entry)
            except ValueError:
                pass
        times.sort(key=float)
        if times:
            self._time_combo.addItems(times)
            self._time_combo.setCurrentIndex(len(times) - 1)
            self._status.setText(f"Found {len(times)} time folder(s).")
        else:
            self._status.setText("No time folders found.")

    def _get_field_path(self) -> str:
        import os as _os
        field_name = self._field_combo.currentText()
        # Map display name to OF field file name
        of_name = {"U_mag": "U"}.get(field_name, field_name)
        return _os.path.join(
            self._dir_edit.text().strip(),
            self._time_combo.currentText(),
            self._editor._region,
            of_name
        )

    def _apply(self):
        import os as _os
        path = self._get_field_path()
        if not _os.path.isfile(path):
            self._status.setText(f"File not found: {path}")
            return

        values = _parse_of_field(path)
        if not values:
            self._status.setText("Could not parse internalField.")
            return

        # For uniform fields: expand to total cell count
        scene = self._editor._scene
        ordered = sorted(scene.all_pipes(), key=lambda p: p.data.creation_idx)
        total_n = sum(p.data.n for p in ordered)

        if len(values) == 1:
            values = values * total_n
        if len(values) < total_n:
            self._status.setText(
                f"Field has {len(values)} values but mesh has {total_n} cells. "
                "Cell count mismatch — check that the case was run with this session's mesh.")
            return

        vmin, vmax = min(values), max(values)
        colors = _field_to_colors(values, vmin, vmax)

        offset = 0
        for pipe in ordered:
            n = pipe.data.n
            pipe.set_field_colors(colors[offset: offset + n])
            offset += n

        field_name = self._field_combo.currentText()
        time_str   = self._time_combo.currentText()
        if _HAS_MPL:
            self._draw_colorbar(vmin, vmax, f"{field_name}  (t = {time_str})")
        self._status.setText(
            f"{field_name} @ t={time_str}  |  min={vmin:.4g}  max={vmax:.4g}")

    def _clear(self):
        for pipe in self._editor._scene.all_pipes():
            pipe.clear_field_colors()
        self._status.setText("Results cleared.")
        if _HAS_MPL:
            self._draw_colorbar(0.0, 1.0, "—")

    def _draw_colorbar(self, vmin: float, vmax: float, label: str):
        import numpy as _np
        self._cb_ax.clear()
        self._cb_ax.set_facecolor("#181825")
        grad = _np.linspace(0, 1, 256).reshape(1, -1)
        self._cb_ax.imshow(grad, aspect="auto", cmap="turbo",
                           extent=[vmin, vmax, 0, 1])
        self._cb_ax.set_yticks([])
        self._cb_ax.tick_params(colors="#cdd6f4", labelsize=7)
        for spine in self._cb_ax.spines.values():
            spine.set_edgecolor("#45475a")
        self._cb_ax.set_title(label, color="#cdd6f4", fontsize=8, pad=2)
        self._cb_canvas.draw_idle()


# --------------------------------------------------------------------------- #
# Main window
# --------------------------------------------------------------------------- #

class PipeNetworkEditor(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("foamForNuclear — 1D-TH Pipe Network Editor")
        self.resize(1300, 800)
        self.setStyleSheet(f"background: {_C_BG.name()}; color: {_C_PANEL_FG.name()};")

        # ---- Scene / view ------------------------------------------------ #
        self._scene = NetworkScene()
        self._view  = NetworkView(self._scene)
        self._scene.item_selected.connect(self._on_item_selected)

        # ---- Properties panel -------------------------------------------- #
        self._props = PropertiesPanel()

        # ---- Splitter ---------------------------------------------------- #
        self._splitter = QSplitter(Qt.Orientation.Horizontal)
        self._splitter.addWidget(self._view)
        self._splitter.addWidget(self._props)
        self._splitter.setStretchFactor(0, 2)
        self._splitter.setStretchFactor(1, 1)
        self._splitter.setHandleWidth(2)
        self.setCentralWidget(self._splitter)

        # ---- Turbulence / region / thermo / run settings -------------------- #
        self._is_turbulent   = False
        self._region         = "fluid"
        import copy as _copy
        self._time_control: dict = _copy.deepcopy(_TIME_CONTROL_DEFAULTS)
        # Full thermo settings dict: 'model' key + one sub-dict per model
        self._thermo_settings: dict = {'model': 'SodiumConst', **_THERMO_DEFAULTS}

        # ---- Toolbar -------------------------------------------------------- #
        self._build_toolbar()

        # ---- Discovery warnings (new models/params without metadata) -------- #
        if _DISCOVERY_WARNINGS:
            self._show_discovery_warnings()

        # ---- Status bar -------------------------------------------------- #
        self.statusBar().setStyleSheet(f"background: {_C_PANEL_BG.name()}; color: #7f849c;")
        self.statusBar().showMessage(
            "Add Pipe → drag to position  |  Connect: click a port to wire  |  Select pipe → use Inlet/Outlet BC buttons to set free-port BCs  |  Double-click connection → pump settings  |  Del → delete selected")

    # ---------------------------------------------------------------------- #
    # ---------------------------------------------------------------------- #
    # Session save / load
    # ---------------------------------------------------------------------- #

    def _save_session(self):
        import json, copy as _copy
        path, _ = QFileDialog.getSaveFileName(
            self, "Save session", "", "FFN GUI session (*.ffngui);;All files (*)")
        if not path:
            return
        if not path.endswith(".ffngui"):
            path += ".ffngui"

        doc = {
            "version": 1,
            "region":   self._region,
            "turbulent": self._is_turbulent,
            "time_control":    _copy.deepcopy(self._time_control),
            "thermo_settings": _copy.deepcopy(self._thermo_settings),
            "pipes": [],
            "connections": [],
        }

        for pipe in self._scene.all_pipes():
            d   = pipe.data
            pos = pipe.scenePos()
            doc["pipes"].append({
                "creation_idx": d.creation_idx,
                "name":    d.name,
                "length":  d.length,
                "dh":      d.dh,
                "n":       d.n,
                "dir_x":   d.dir_x, "dir_y":   d.dir_y, "dir_z":   d.dir_z,
                "elbow_r": d.elbow_r,
                "rotation_deg": d.rotation_deg,
                "orig_x":  d.orig_x, "orig_y":  d.orig_y, "orig_z":  d.orig_z,
                "inlet_bcs":  d.inlet_bcs,
                "outlet_bcs": d.outlet_bcs,
                "structure_dh": d.structure_dh,
                "structure_vf": d.structure_vf,
                "drag_model":   d.drag_model,
                "drag_params":  d.drag_params,
                "ht_model":     d.ht_model,
                "ht_params":    d.ht_params,
                "power_model":  d.power_model,
                "power_params": d.power_params,
                "scene_x": pos.x(),
                "scene_y": pos.y(),
            })

        for conn in self._scene.all_connections():
            p = conn.data.pump
            doc["connections"].append({
                "src": conn.src_pipe.data.name,
                "dst": conn.dst_pipe.data.name,
                "loss_coeff": conn.data.loss_coeff,
                "pump": {
                    "enabled":    p.enabled,
                    "model_type": p.model_type,
                    "QR": p.QR, "HR": p.HR, "omegaR": p.omegaR,
                    "omega0": p.omega0, "inertia": p.inertia,
                    "TR": p.TR, "rhoR": p.rhoR,
                    "trip_type": p.trip_type, "trip_time": p.trip_time,
                    "poly_coeffs": p.poly_coeffs,
                    "poly_nominal_speed": p.poly_nominal_speed,
                    "poly_speed_table":   p.poly_speed_table,
                },
            })

        with open(path, "w") as fh:
            json.dump(doc, fh, indent=2)
        self.statusBar().showMessage(f"Session saved → {path}")

    def _load_session(self):
        import json, copy as _copy
        path, _ = QFileDialog.getOpenFileName(
            self, "Load session", "", "FFN GUI session (*.ffngui);;All files (*)")
        if not path:
            return
        try:
            with open(path) as fh:
                doc = json.load(fh)
        except Exception as e:
            self.statusBar().showMessage(f"Load failed: {e}")
            return

        # Clear scene
        for item in list(self._scene.items()):
            self._scene.removeItem(item)
        PipeData._count = 0

        # Restore global settings
        self._region         = doc.get("region", "fluid")
        self._is_turbulent   = doc.get("turbulent", False)
        self._time_control   = doc.get("time_control",    _copy.deepcopy(_TIME_CONTROL_DEFAULTS))
        self._thermo_settings = doc.get("thermo_settings", {"model": "SodiumConst"})

        # Recreate pipes
        pipe_map: dict = {}
        for pd in sorted(doc.get("pipes", []), key=lambda x: x.get("creation_idx", 0)):
            PipeData._count += 1
            data = PipeData.__new__(PipeData)
            data.__init__()          # re-run init (increments count again)
            # Override with saved values
            data.creation_idx = pd["creation_idx"]
            data.name       = pd["name"]
            data.length     = pd["length"]
            data.dh         = pd["dh"]
            data.n          = pd["n"]
            data.dir_x      = pd["dir_x"]
            data.dir_y      = pd["dir_y"]
            data.dir_z      = pd["dir_z"]
            data.elbow_r    = pd.get("elbow_r", 1.0)
            data.rotation_deg = pd.get("rotation_deg", 0.0)
            data.orig_x     = pd.get("orig_x", 0.0)
            data.orig_y     = pd.get("orig_y", 0.0)
            data.orig_z     = pd.get("orig_z", 0.0)
            data.inlet_bcs  = pd.get("inlet_bcs",  _copy.deepcopy(_DEFAULT_INLET_BCS))
            data.outlet_bcs = pd.get("outlet_bcs", _copy.deepcopy(_DEFAULT_OUTLET_BCS))
            data.structure_dh  = pd.get("structure_dh", data.dh)
            data.structure_vf  = pd.get("structure_vf", 0.5)
            data.drag_model    = pd.get("drag_model",  "none")
            data.drag_params   = pd.get("drag_params", {})
            data.ht_model      = pd.get("ht_model",   "none")
            data.ht_params     = pd.get("ht_params",  {})
            data.power_model   = pd.get("power_model", "none")
            data.power_params  = pd.get("power_params", {})

            item = PipeItem(data, pd["scene_x"], pd["scene_y"])
            self._scene.addItem(item)
            pipe_map[data.name] = item

        # Recreate connections
        for cd in doc.get("connections", []):
            src = pipe_map.get(cd["src"])
            dst = pipe_map.get(cd["dst"])
            if src is None or dst is None:
                continue
            conn_data = ConnectionData()
            conn_data.loss_coeff = cd.get("loss_coeff", 0.0)
            pd_pump = cd.get("pump", {})
            p = conn_data.pump
            p.enabled    = pd_pump.get("enabled", False)
            p.model_type = pd_pump.get("model_type", "homologous")
            for attr in ("QR","HR","omegaR","omega0","inertia","TR","rhoR",
                         "trip_time","poly_nominal_speed"):
                if attr in pd_pump:
                    setattr(p, attr, pd_pump[attr])
            for attr in ("trip_type","poly_coeffs","poly_speed_table"):
                if attr in pd_pump:
                    setattr(p, attr, pd_pump[attr])
            conn = ConnectionItem(src, dst, conn_data)
            self._scene.addItem(conn)

        self._fit_view()
        self.statusBar().showMessage(f"Session loaded ← {path}")

    # ---------------------------------------------------------------------- #
    # Results viewer
    # ---------------------------------------------------------------------- #

    def _open_results_dialog(self):
        if not hasattr(self, "_results_dlg") or self._results_dlg is None:
            # Pre-fill case dir from run dialog if open, otherwise use cwd
            case_dir = os.getcwd()
            if hasattr(self, "_run_dialog") and self._run_dialog is not None:
                case_dir = getattr(self._run_dialog, "_cwd", case_dir)
            self._results_dlg = ResultsDialog(self, case_dir, parent=self)
            self._results_dlg.destroyed.connect(
                lambda: setattr(self, "_results_dlg", None))
        self._results_dlg.show()
        self._results_dlg.raise_()
        self._results_dlg.activateWindow()

    # ---------------------------------------------------------------------- #
    # Discovery warnings
    # ---------------------------------------------------------------------- #

    def _show_discovery_warnings(self):
        """Show a one-time info dialog when newly discovered model params have no metadata."""
        editor_path = __file__

        # Deduplicate while preserving order
        seen = set()
        unique = [w for w in _DISCOVERY_WARNINGS if not (w in seen or seen.add(w))]

        meta_lines     = [w for w in unique if w.startswith("[_PARAM_META]")]
        default_lines  = [w for w in unique if w.startswith("[_PARAM_DEFAULTS]")]

        sections = []
        if default_lines:
            sections.append(
                "── Missing _PARAM_DEFAULTS entries ──────────────────────────────────\n"
                "These params are REQUIRED by a model but have no fallback default.\n"
                "Without an entry they are silently skipped (param won't appear in GUI).\n\n"
                "Add to _PARAM_DEFAULTS in:\n"
                f"  {editor_path}\n\n"
                + "\n".join(f"  {l.split('—')[1].strip()}" for l in default_lines)
            )
        if meta_lines:
            # Extract unique param names only (many classes may share the same param)
            param_names = sorted({l.split(".")[1].split(" ")[0] for l in meta_lines})
            sections.append(
                "── Missing _PARAM_META entries ──────────────────────────────────────\n"
                "These params are shown in the GUI but use a generic label and range.\n"
                "Add entries for better UX (format: \"name\": (\"Label\", lo, hi, decimals)).\n\n"
                "Add to _PARAM_META in:\n"
                f"  {editor_path}\n\n"
                "  Parameters needing entries:\n"
                + "\n".join(f"    \"{p}\": (\"Label [units]\", lo, hi, decimals),"
                            for p in param_names)
            )

        dlg = QDialog(self)
        dlg.setWindowTitle("GUI: model metadata gaps detected")
        dlg.resize(720, 420)
        lay = QVBoxLayout(dlg)

        lbl = QLabel(
            f"<b>{len(unique)} newly discovered model parameter(s) are missing metadata.</b><br>"
            "The GUI is fully functional — this is just a heads-up for the developer.<br>"
            "Dismiss this dialog and add the entries below to silence it on next launch."
        )
        lbl.setWordWrap(True)
        lay.addWidget(lbl)

        txt = QPlainTextEdit("\n\n".join(sections))
        txt.setReadOnly(True)
        txt.setFont(QFont("Monospace", 9))
        txt.setStyleSheet(f"background: {_C_BG.name()}; color: #a6e3a1;")
        lay.addWidget(txt)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok)
        btns.accepted.connect(dlg.accept)
        lay.addWidget(btns)

        dlg.exec()

    # ---------------------------------------------------------------------- #
    # Toolbar
    # ---------------------------------------------------------------------- #

    def _build_toolbar(self):
        tb = QToolBar("Tools")
        tb.setMovable(False)
        tb.setStyleSheet(
            f"QToolBar {{ background: {_C_PANEL_BG.name()}; border-bottom: 1px solid #313244; }}"
            "QToolButton { color: #cdd6f4; padding: 4px 10px; }"
            "QToolButton:hover { background: #313244; }"
        )
        self.addToolBar(tb)

        def _btn(label, tip, slot):
            a = QAction(label, self)
            a.setToolTip(tip)
            a.triggered.connect(slot)
            tb.addAction(a)
            return a

        _btn("＋ Pipe",       "Add new pipe",              self._add_pipe)
        tb.addSeparator()
        _btn("⌫  Delete",    "Delete selected (Del)",      self._scene.remove_selected)
        tb.addSeparator()
        _btn("⟲  Fit view",  "Fit all pipes in view",      self._fit_view)
        tb.addSeparator()

        # Turbulence toggle
        tb.addWidget(QLabel("  "))
        self._turb_cb = QCheckBox("Turbulent")
        self._turb_cb.setStyleSheet("color: #cdd6f4;")
        self._turb_cb.toggled.connect(lambda v: setattr(self, '_is_turbulent', v))
        tb.addWidget(self._turb_cb)

        # Region name
        tb.addWidget(QLabel("  Region: "))
        self._region_edit = QLineEdit(self._region)
        self._region_edit.setMaximumWidth(80)
        self._region_edit.setStyleSheet(
            "background: #313244; color: #cdd6f4; border: 1px solid #45475a; padding: 2px 4px;")
        self._region_edit.textChanged.connect(lambda v: setattr(self, '_region', v))
        tb.addWidget(self._region_edit)

        # Fluid / thermophysical model
        tb.addSeparator()
        self._fluid_btn = QPushButton(
            f"⚙  Fluid: {self._thermo_settings['model']}")
        self._fluid_btn.setStyleSheet(_BTN_FLUID_STYLE)
        self._fluid_btn.setToolTip("Configure thermophysical fluid model")
        self._fluid_btn.clicked.connect(self._open_fluid_settings)
        tb.addWidget(self._fluid_btn)

        # Time control
        tb.addSeparator()
        self._time_btn = QPushButton("⏱  Time Control")
        self._time_btn.setStyleSheet(_BTN_FLUID_STYLE)
        self._time_btn.setToolTip("Configure time stepping and output settings")
        self._time_btn.clicked.connect(self._open_time_control)
        tb.addWidget(self._time_btn)

        # Save / Load session
        tb.addSeparator()
        _btn("💾  Save", "Save session to .ffngui file", self._save_session)
        _btn("📂  Load", "Load session from .ffngui file", self._load_session)

        tb.addSeparator()
        _btn("📄 Export script", "Generate Python mesh script", self._export_script)
        tb.addSeparator()
        self._run_btn = QPushButton("▶  Run Case")
        self._run_btn.setStyleSheet(
            "QPushButton { background:#a6e3a1; color:#1e1e2e; font-weight:bold;"
            "  border:none; padding:5px 14px; }"
            "QPushButton:hover { background:#94e2b0; }")
        self._run_btn.setToolTip("Open run panel: setup mesh and run solver")
        self._run_btn.clicked.connect(self._open_run_dialog)
        tb.addWidget(self._run_btn)

        # Results viewer
        tb.addSeparator()
        self._results_btn = QPushButton("📊  Results")
        self._results_btn.setStyleSheet(
            "QPushButton { background: #313244; color: #fab387;"
            "  border: 1px solid #45475a; padding: 5px 14px; }"
            "QPushButton:hover { background: #3d3f51; }")
        self._results_btn.setToolTip("View OpenFOAM field results on the canvas")
        self._results_btn.clicked.connect(self._open_results_dialog)
        tb.addWidget(self._results_btn)

    # ---------------------------------------------------------------------- #
    # Toolbar actions
    # ---------------------------------------------------------------------- #

    def _add_pipe(self):
        # Place new pipe roughly in the centre of the current view
        centre = self._view.mapToScene(
            self._view.viewport().rect().center())
        item = self._scene.add_pipe(centre.x() - _PIPE_W/2,
                                    centre.y() - _PIPE_H/2)
        self._scene.clearSelection()
        item.setSelected(True)
        self._props.show_item(item)

    def _enter_wire_mode(self):
        # Toolbar Connect button: just tell user to click a port directly
        self.statusBar().showMessage(
            "Wire mode: click any port (coloured dot) on a pipe to start a connection, "
            "then click a port on another pipe to finish  |  Esc to cancel")

    def _fit_view(self):
        self._view.fitInView(
            self._scene.itemsBoundingRect().adjusted(-40, -40, 40, 40),
            Qt.AspectRatioMode.KeepAspectRatio)

    def _open_fluid_settings(self):
        """Open the FluidDialog to configure thermophysical properties."""
        dlg = FluidDialog(self._thermo_settings, parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._thermo_settings = dlg.result_settings
            self._fluid_btn.setText(
                f"⚙  Fluid: {self._thermo_settings['model']}")

    def _open_time_control(self):
        """Open the TimeControlDialog."""
        dlg = TimeControlDialog(self._time_control, parent=self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self._time_control = dlg.time_control

    def _open_run_dialog(self):
        """Open the RunDialog (non-modal — stays open while editing)."""
        if not hasattr(self, '_run_dialog') or self._run_dialog is None:
            self._run_dialog = RunDialog(
                self._scene, self._is_turbulent, self._region,
                self._thermo_settings, self._time_control, parent=self)
            self._run_dialog.destroyed.connect(
                lambda: setattr(self, '_run_dialog', None))
        self._run_dialog.show()
        self._run_dialog.raise_()
        self._run_dialog.activateWindow()

    def _export_script(self):
        gen = ScriptGenerator(
            self._scene, self._is_turbulent, self._region,
            thermo_settings=self._thermo_settings,
            time_control=self._time_control,
        )
        script = gen.generate()
        dlg    = ScriptDialog(script, self)
        dlg.exec()

    def _on_item_selected(self, item):
        self._props.show_item(item)

    # ---------------------------------------------------------------------- #
    # Key shortcuts
    # ---------------------------------------------------------------------- #

    def showEvent(self, event):
        super().showEvent(event)
        w = self._splitter.width()
        if w > 10:
            self._splitter.setSizes([int(w * 2 / 3), int(w * 1 / 3)])

    def keyPressEvent(self, event):
        super().keyPressEvent(event)


# --------------------------------------------------------------------------- #
# Entry point
# --------------------------------------------------------------------------- #

def run_pipe_network_editor():
    app = QApplication.instance() or QApplication(sys.argv)
    win = PipeNetworkEditor()
    win.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    run_pipe_network_editor()
