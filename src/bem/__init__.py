"""Steady blade-element momentum aerodynamic loads."""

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
from bem.xfoil import XfoilAnalysis, XfoilCache, XfoilError, XfoilRunner, xfoil_polar

__version__ = "0.2.0"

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
    "rotor_loads",
    "thin_aerofoil_polar",
    "xfoil_polar",
]
