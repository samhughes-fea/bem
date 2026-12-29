"""Steady fluid loads on one blade: blade-element momentum, chordwise pressure and water loads."""

from bem.finite_plate import FinitePlateAddedMass, finite_plate_added_mass
from bem.load import (
    FALLBACK_NING,
    FALLBACK_NONE,
    FALLBACKS,
    AerodynamicLoadCase,
    Inflow,
    OperatingPoint,
    OuterShape,
    SectionPolar,
    StationInflow,
    aerodynamic_load_case,
)
from bem.losses import (
    LOSS_MODELS,
    LOSS_NONE,
    LOSS_PRANDTL,
    LOSS_PRANDTL_BUHL,
)
from bem.polars import (
    Polar,
    PolarExtrapolator,
    StationPolars,
    ViternaExtrapolator,
    thin_aerofoil_polar,
)
from bem.pressure import (
    CpCurve,
    CpProvider,
    StallAwareCpProvider,
    ThinAerofoilCpProvider,
    XfoilCpProvider,
)
from bem.rotor import RotorLoads, rotor_loads
from bem.water import (
    buoyancy_per_length,
    cavitation_margin,
    edgewise_added_mass_per_length,
    plate_added_inertia_per_length,
    plate_added_mass_per_length,
)
from bem.xfoil import XfoilAnalysis, XfoilCache, XfoilError, XfoilRunner, xfoil_polar

__version__ = "0.3.0"

__all__ = [
    "FALLBACKS",
    "FALLBACK_NING",
    "FALLBACK_NONE",
    "LOSS_MODELS",
    "LOSS_NONE",
    "LOSS_PRANDTL",
    "LOSS_PRANDTL_BUHL",
    "AerodynamicLoadCase",
    "CpCurve",
    "CpProvider",
    "FinitePlateAddedMass",
    "Inflow",
    "OperatingPoint",
    "OuterShape",
    "Polar",
    "PolarExtrapolator",
    "RotorLoads",
    "SectionPolar",
    "StallAwareCpProvider",
    "StationInflow",
    "StationPolars",
    "ThinAerofoilCpProvider",
    "ViternaExtrapolator",
    "XfoilAnalysis",
    "XfoilCache",
    "XfoilCpProvider",
    "XfoilError",
    "XfoilRunner",
    "aerodynamic_load_case",
    "buoyancy_per_length",
    "cavitation_margin",
    "edgewise_added_mass_per_length",
    "finite_plate_added_mass",
    "plate_added_inertia_per_length",
    "plate_added_mass_per_length",
    "rotor_loads",
    "thin_aerofoil_polar",
    "xfoil_polar",
]
