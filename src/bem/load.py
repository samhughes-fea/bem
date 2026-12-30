"""Blade-element momentum loads in the blade frame B.

Section forces are reported in the geometry kernel's blade frame B: ``X``
flapwise toward the suction side, ``Y`` edgewise toward the trailing edge,
``Z`` along the span, right-handed. B is pitched with the blade and is not
turned by the section twist. ``r`` is the distance from the rotor axis.

The default momentum balance is the steady annular solution: no tip loss, no
hub loss and no turbulent-wake correction. Prandtl tip and hub loss, and the
Buhl high-induction correction, are a labelled variant of that balance. One
blade is solved. ``n_blades`` enters through the rotor solidity and, when
Prandtl loss is selected, through the loss factor.

A station takes one of three paths. A parked rotor (zero rotor speed) has no
induction: the section sees the free stream. A rotating station whose axial
or in-plane inflow is not positive (yawed inflow whose in-plane part exceeds
``Ω r`` near the root) is outside the annular momentum domain and takes the
same free-stream load; it is flagged on the load case. Every other station is
the annular balance, solved by the half-step iteration. ``fallback="ning"``
hands a station whose iteration fails to Ning's guaranteed-convergence
residual (:mod:`bem.ning`) instead of raising.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from bem.losses import (
    LOSS_MODELS,
    LOSS_NONE,
    LOSS_PRANDTL_BUHL,
    axial_induction,
    prandtl_factor,
)
from bem.ning import NingStation, solve_ning, windmill_residual
from bem.pressure import CpCurve, CpProvider
from bem.stage_log import stage

SectionPolar = Callable[[str, float], tuple[float, float, float]]

# Half-step iteration contracts linearly. At the RM1 station r = 2.35 m the
# residual is still just above 1e-12 after 80 steps, and the fixed point is
# an ordinary annular balance. 400 steps let that contraction finish. A
# residual that never settles still raises the same non-convergence error.
# blade-numbers: public-inputs, the RM1 station of tests/test_aerodynamic_load_case.py
_MAX_ITERATIONS = 400
_TOLERANCE = 1e-12
_VANISHED_SPEED = 1e-14
# A stationary point of the iteration is accepted under ``fallback="ning"``
# only if it solves the BEM equations to this residual (Ning's form). The
# iteration has a spurious stationary point at a' = -1 that is not a root.
_RESIDUAL_LIMIT = 1e3 * _TOLERANCE

FALLBACK_NONE = "none"
FALLBACK_NING = "ning"
FALLBACKS = (FALLBACK_NONE, FALLBACK_NING)


@dataclass(frozen=True)
class Inflow:
    """Axial freestream.

    ``speed_m_s`` is the axial speed. In the zero-pitch blade frame B it points
    along ``+X``, from the pressure side toward the suction side.
    ``dynamic_viscosity_pa_s`` gives the section Reynolds number
    ``ρ W c / μ`` on the load case; chordwise pressure needs it.
    """

    speed_m_s: float
    density_kg_m3: float = 1.225
    dynamic_viscosity_pa_s: float | None = None

    def __post_init__(self) -> None:
        speed = _finite("inflow speed", self.speed_m_s)
        density = _finite("density", self.density_kg_m3)
        if speed < 0.0:
            raise ValueError("inflow speed must be >= 0")
        if density <= 0.0:
            raise ValueError("density must be positive")
        if self.dynamic_viscosity_pa_s is not None:
            viscosity = _finite("dynamic viscosity", self.dynamic_viscosity_pa_s)
            if viscosity <= 0.0:
                raise ValueError("dynamic viscosity must be positive")
            object.__setattr__(self, "dynamic_viscosity_pa_s", viscosity)
        object.__setattr__(self, "speed_m_s", speed)
        object.__setattr__(self, "density_kg_m3", density)


@dataclass(frozen=True)
class StationInflow:
    """Free stream that varies along the blade, one value per station.

    ``axial_m_s`` is the axial free stream at each station (a sheared current
    or wind profile, wave orbital velocity along the blade at one azimuth).
    ``tangential_m_s`` is the in-plane free stream along the section's
    direction of rotation, positive where it adds to ``Ω r`` (yawed or skewed
    inflow at the loaded blade's azimuth). Omitted, it is zero.
    """

    axial_m_s: Sequence[float]
    tangential_m_s: Sequence[float] | None = None

    def __post_init__(self) -> None:
        axial = tuple(_finite("station axial inflow", value) for value in self.axial_m_s)
        if not axial:
            raise ValueError("station inflow needs at least one station")
        if self.tangential_m_s is None:
            tangential = tuple(0.0 for _ in axial)
        else:
            tangential = tuple(
                _finite("station tangential inflow", value) for value in self.tangential_m_s)
        if len(tangential) != len(axial):
            raise ValueError("station axial and tangential inflow must have the same length")
        object.__setattr__(self, "axial_m_s", axial)
        object.__setattr__(self, "tangential_m_s", tangential)


@dataclass(frozen=True)
class OperatingPoint:
    """The rotor condition asked for, recorded on the load case.

    ``station_inflow`` replaces the uniform axial ``inflow.speed_m_s`` at each
    station and adds the in-plane free stream. ``inflow`` still carries the
    density, and its speed is recorded as the reference (hub) speed.
    """

    inflow: Inflow
    rotor_speed_rad_s: float
    pitch_deg: float
    n_blades: int
    station_inflow: StationInflow | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.inflow, Inflow):
            raise TypeError("inflow must be an Inflow")
        speed = _finite("rotor speed", self.rotor_speed_rad_s)
        pitch = _finite("pitch", self.pitch_deg)
        if speed < 0.0:
            raise ValueError("rotor speed must be >= 0")
        if isinstance(self.n_blades, bool) or not isinstance(self.n_blades, int):
            raise TypeError("n_blades must be an int")
        if self.n_blades < 1:
            raise ValueError("n_blades must be >= 1")
        if self.station_inflow is not None and not isinstance(
                self.station_inflow, StationInflow):
            raise TypeError("station_inflow must be a StationInflow")
        if speed == 0.0 and self.inflow.speed_m_s == 0.0 and self.station_inflow is None:
            raise ValueError("inflow speed and rotor speed cannot both be zero")
        object.__setattr__(self, "rotor_speed_rad_s", speed)
        object.__setattr__(self, "pitch_deg", pitch)

    def station_speeds(self, n_stations: int) -> tuple[tuple[float, ...], tuple[float, ...]]:
        """Axial and in-plane free stream at ``n_stations`` stations.

        The in-plane free stream is the tangential part only; ``Ω r`` is not
        included.
        """

        if self.station_inflow is None:
            return ((self.inflow.speed_m_s,) * n_stations, (0.0,) * n_stations)
        axial = tuple(self.station_inflow.axial_m_s)
        if len(axial) != n_stations:
            raise ValueError("station inflow must have one value per outer-shape station")
        tangential = self.station_inflow.tangential_m_s
        assert tangential is not None
        return axial, tuple(tangential)


@dataclass(frozen=True)
class OuterShape:
    """Chord, twist and aerofoil at radial stations.

    ``r_m`` is the distance from the rotor axis, in metres, strictly
    increasing. ``twist_deg`` is positive when it rotates the nose toward the
    axial inflow (it is subtracted from the inflow angle). ``aerofoil`` is the
    label passed to the section polar at that station. ``hub_radius_m`` and
    ``tip_radius_m`` are required for Prandtl tip and hub loss.
    ``width_m`` is the width of the annulus each station stands for; rotor
    totals (:func:`bem.rotor.rotor_loads`) need it and the tip radius.

    ``reference_chord_fraction`` says where on the chord line the section's
    force acts and its moment is taken: the distance from the leading edge
    over the chord, 0 to 1, one value per station. It is the point the
    polar's ``Cm`` is about (windIO's ``aerodynamic_center``), often 0.25 but
    not always. It changes no number; the load case carries it to whoever
    puts the load on a structure. ``None``, the default, means not stated,
    and no value is assumed.
    """

    r_m: Sequence[float]
    chord_m: Sequence[float]
    twist_deg: Sequence[float]
    aerofoil: Sequence[str]
    hub_radius_m: float | None = None
    tip_radius_m: float | None = None
    width_m: Sequence[float] | None = None
    reference_chord_fraction: Sequence[float] | None = None

    def __post_init__(self) -> None:
        z = tuple(_finite("r", value) for value in self.r_m)
        chord = tuple(_finite("chord", value) for value in self.chord_m)
        twist = tuple(_finite("twist", value) for value in self.twist_deg)
        aerofoil = tuple(self.aerofoil)
        n = len(z)
        if n < 1:
            raise ValueError("outer shape needs at least one station")
        if not (len(chord) == len(twist) == len(aerofoil) == n):
            raise ValueError("r, chord, twist and aerofoil must have the same length")
        if any(value <= 0.0 for value in z):
            raise ValueError("r must be the positive distance from the rotor axis")
        if n > 1 and any(b <= a for a, b in zip(z, z[1:])):
            raise ValueError("r must be strictly increasing")
        if any(value <= 0.0 for value in chord):
            raise ValueError("chord must be positive")
        if any(not isinstance(name, str) or not name.strip() for name in aerofoil):
            raise ValueError("each aerofoil must be a non-empty string")
        hub, tip = _extents(self.hub_radius_m, self.tip_radius_m, z)
        width: tuple[float, ...] | None = None
        if self.width_m is not None:
            width = tuple(_finite("width", value) for value in self.width_m)
            if len(width) != n:
                raise ValueError("width must have one value per station")
            if any(value <= 0.0 for value in width):
                raise ValueError("width must be positive")
        reference = _chord_fractions(self.reference_chord_fraction, n)
        object.__setattr__(self, "reference_chord_fraction", reference)
        object.__setattr__(self, "width_m", width)
        object.__setattr__(self, "r_m", z)
        object.__setattr__(self, "chord_m", chord)
        object.__setattr__(self, "twist_deg", twist)
        object.__setattr__(self, "aerofoil", aerofoil)
        object.__setattr__(self, "hub_radius_m", hub)
        object.__setattr__(self, "tip_radius_m", tip)

    def __getattr__(self, name: str) -> Any:
        return _deprecated_alias(self, name)


@dataclass(frozen=True)
class AerodynamicLoadCase:
    """Distributed aerodynamic load at the outer-shape stations.

    Lift and drag are section forces per unit span, perpendicular to and along
    the relative wind. ``force_X_n_per_m`` (flapwise, toward the suction
    side) and ``force_Y_n_per_m`` (edgewise, toward the trailing edge) are
    that resultant in the blade frame B. Pitch moment is per unit span,
    positive nose-up: a moment about ``+Z`` in B, which turns the leading edge
    toward the suction side.

    ``reference_chord_fraction`` is the point on the chord line where the
    force acts and which the pitch moment is about: the distance from the
    leading edge over the chord at each station, as given on the outer shape.
    To move the load to another point, move the force there and add its moment
    about that point to the pitch moment, both positive nose-up. ``None``
    means the outer shape did not say; do not read it as 0.25.

    ``normal_force_n_per_m`` and ``tangential_force_n_per_m`` are the same
    resultant in the rotor plane, per blade: along the rotor axis (thrust,
    ``L cos φ + D sin φ``) and in the plane of rotation (driving torque,
    ``L sin φ − D cos φ``). They are derived from lift, drag and the inflow
    angle when not given.

    Arrays have shape ``(n,)`` in station order. ``operating_point`` is the
    condition that was solved. Inflow angle, angle of attack, induction, the
    Prandtl loss factor and the induction iteration history are the solved
    state at each station. The default annular solve stores a loss factor of 1.
    ``relative_speed_m_s``, ``lift_coefficient`` and ``drag_coefficient`` are
    the relative wind and the polar values at the solved angle of attack.
    ``used_fallback`` marks stations solved by Ning's residual and
    ``free_stream`` stations outside the annular momentum domain, which carry
    the free-stream load with no induction. A parked rotor is not flagged as
    free stream: every station of it has no induction.

    ``reynolds`` is ``ρ W c / μ`` at each station when the inflow has a
    viscosity. ``pressure`` is the chordwise Cp of each station at its solved
    angle of attack, when a pressure provider was given; empty otherwise.
    """

    operating_point: OperatingPoint
    r_m: np.ndarray
    lift_n_per_m: np.ndarray
    drag_n_per_m: np.ndarray
    pitch_moment_nm_per_m: np.ndarray
    force_X_n_per_m: np.ndarray
    force_Y_n_per_m: np.ndarray
    inflow_angle_rad: np.ndarray
    angle_of_attack_rad: np.ndarray
    axial_induction: np.ndarray
    tangential_induction: np.ndarray
    loss_factor: np.ndarray | None = None
    loss_model: str = LOSS_NONE
    convergence_history: tuple[np.ndarray, ...] = ()
    relative_speed_m_s: np.ndarray | None = None
    lift_coefficient: np.ndarray | None = None
    drag_coefficient: np.ndarray | None = None
    normal_force_n_per_m: np.ndarray | None = None
    tangential_force_n_per_m: np.ndarray | None = None
    used_fallback: np.ndarray | None = None
    free_stream: np.ndarray | None = None
    fallback: str = FALLBACK_NONE
    reynolds: np.ndarray | None = None
    pressure: tuple[CpCurve, ...] = ()
    reference_chord_fraction: np.ndarray | None = None

    def __post_init__(self) -> None:
        if self.loss_model not in LOSS_MODELS:
            raise ValueError(f"loss_model must be one of {list(LOSS_MODELS)}")
        if self.fallback not in FALLBACKS:
            raise ValueError(f"fallback must be one of {list(FALLBACKS)}")
        shape = np.asarray(self.r_m).shape
        if self.loss_factor is None:
            object.__setattr__(self, "loss_factor", np.ones(shape, dtype=np.float64))
        history = tuple(np.asarray(item, dtype=np.float64) for item in self.convergence_history)
        if history and len(history) != shape[0]:
            raise ValueError("convergence_history length must equal the number of stations")
        for item in history:
            if item.ndim != 2 or item.shape[1] != 3:
                raise ValueError(
                    "each station history must have shape (n_iterations, 3): "
                    "axial induction, tangential induction, residual")
        object.__setattr__(self, "convergence_history", history)
        curves = tuple(self.pressure)
        if curves and len(curves) != shape[0]:
            raise ValueError("pressure must have one curve per station")
        object.__setattr__(self, "pressure", curves)
        reference = _chord_fractions(self.reference_chord_fraction, shape[0] if shape else 1)
        object.__setattr__(
            self, "reference_chord_fraction",
            None if reference is None else np.asarray(reference, dtype=np.float64))
        phi = np.asarray(self.inflow_angle_rad, dtype=np.float64)
        lift = np.asarray(self.lift_n_per_m, dtype=np.float64)
        drag = np.asarray(self.drag_n_per_m, dtype=np.float64)
        if self.normal_force_n_per_m is None:
            object.__setattr__(
                self, "normal_force_n_per_m", lift * np.cos(phi) + drag * np.sin(phi))
        if self.tangential_force_n_per_m is None:
            object.__setattr__(
                self, "tangential_force_n_per_m", lift * np.sin(phi) - drag * np.cos(phi))
        for name in ("used_fallback", "free_stream"):
            flags = getattr(self, name)
            object.__setattr__(
                self, name,
                np.zeros(shape, dtype=bool) if flags is None else np.asarray(flags, dtype=bool))

    def __getattr__(self, name: str) -> Any:
        return _deprecated_alias(self, name)


def _chord_fractions(values: Any, n: int) -> tuple[float, ...] | None:
    """The reference point at each of ``n`` stations, or ``None`` when not stated."""

    if values is None:
        return None
    if np.ndim(values) != 1 or len(values) != n:
        raise ValueError("reference_chord_fraction must have one value per station")
    fractions = tuple(_finite("reference_chord_fraction", value) for value in values)
    if any(not 0.0 <= value <= 1.0 for value in fractions):
        raise ValueError(
            "reference_chord_fraction must lie between 0 (leading edge) and 1 (trailing edge)")
    return fractions


#: names before the blade frame B (bem 0.2): old name -> (new name, note)
_DEPRECATED = {
    "z_m": ("r_m", "the distance from the rotor axis is r"),
    "force_x_n_per_m": ("force_Y_n_per_m", "the old x is B's Y, edgewise toward the trailing edge"),
    "force_y_n_per_m": ("force_X_n_per_m", "the old y is B's X, flapwise toward the suction side"),
}


def _deprecated_alias(owner: object, name: str) -> Any:
    """Read a renamed attribute under its old name, with a DeprecationWarning."""

    if name in _DEPRECATED:
        new, note = _DEPRECATED[name]
        warnings.warn(f"{type(owner).__name__}.{name} is deprecated; use {new} ({note})",
                      DeprecationWarning, stacklevel=3)
        return getattr(owner, new)
    raise AttributeError(f"{type(owner).__name__!r} object has no attribute {name!r}")


def aerodynamic_load_case(
    outer_shape: OuterShape,
    operating_point: OperatingPoint,
    polar: SectionPolar,
    *,
    loss_model: str = LOSS_NONE,
    fallback: str = FALLBACK_NONE,
    pressure: CpProvider | None = None,
) -> AerodynamicLoadCase:
    """Solve steady blade-element momentum at each outer-shape station.

    Parameters
    ----------
    outer_shape
        Chord, twist and aerofoil along the span. ``r`` is the radius.
        Prandtl loss also needs ``hub_radius_m`` and ``tip_radius_m``.
    operating_point
        Axial inflow, rotor speed, collective pitch and blade count, and
        optionally the free stream at each station (shear, yaw). Zero rotor
        speed is a parked rotor: no induction at any station.
    polar
        ``(aerofoil, alpha_rad) -> (Cl, Cd, Cm)``. ``Cm`` is positive nose-up.
        The pitch moment is ``0.5 ρ W² c² Cm`` about the polar's reference
        point, which ``outer_shape.reference_chord_fraction`` states.
        The coefficient is taken from the polar; this solver does not replace
        it with zero.
    loss_model
        ``none`` is the default annular balance. ``prandtl`` applies Prandtl
        tip and hub loss. ``prandtl_buhl`` applies that loss and Buhl's
        high-induction correction. Neither is the default.
    fallback
        ``none`` (the default) raises when the iteration at a station fails.
        ``ning`` solves that station with Ning's guaranteed-convergence
        residual in the inflow angle (windmill state, then propeller brake)
        and marks it in ``used_fallback``. Under ``ning`` an iteration that
        settles on a point that does not solve the BEM residual is also
        handed to the fallback.
    pressure
        Chordwise Cp at each station's solved angle of attack and Reynolds
        number, from ``pressure.curve(aerofoil, alpha_deg, reynolds, cn)``
        with ``cn = Cl cos α + Cd sin α``. Needs the inflow viscosity.

    Returns
    -------
    AerodynamicLoadCase
        Lift, drag and pitch moment in the blade frame B, with the operating
        point, the solved induction, the loss factor and the induction
        iteration history at each station.

    Raises
    ------
    RuntimeError
        ``relative velocity vanished at r = ...`` when the induction at a
        station cancels the relative wind. The error carries that station's
        ``axial_induction``, ``tangential_induction`` and ``radius``. The
        station is not returned as a load and is not dropped. Under
        ``fallback="ning"`` this is raised only when Ning's residual has no
        root either.

    Examples
    --------
    >>> outer = OuterShape(r_m=(10.0, 20.0), chord_m=(1.5, 1.5), twist_deg=(0.0, 0.0),
    ...                    aerofoil=("plate", "plate"))
    >>> point = OperatingPoint(inflow=Inflow(speed_m_s=8.0, density_kg_m3=1.25),
    ...                        rotor_speed_rad_s=1.2, pitch_deg=0.0, n_blades=3)
    >>> case = aerodynamic_load_case(outer, point, lambda aerofoil, alpha: (0.0, 0.04, 0.02))
    >>> len(case.force_X_n_per_m)
    2
    """

    with stage("bem", "bem") as rec:
        if isinstance(outer_shape, OuterShape):
            rec.set("stations", len(outer_shape.r_m))
        return _aerodynamic_load_case(
            outer_shape, operating_point, polar, loss_model=loss_model, fallback=fallback,
            pressure=pressure)


def _aerodynamic_load_case(
    outer_shape: OuterShape,
    operating_point: OperatingPoint,
    polar: SectionPolar,
    *,
    loss_model: str,
    fallback: str,
    pressure: CpProvider | None,
) -> AerodynamicLoadCase:
    if not isinstance(outer_shape, OuterShape):
        raise TypeError("outer_shape must be an OuterShape")
    if not isinstance(operating_point, OperatingPoint):
        raise TypeError("operating_point must be an OperatingPoint")
    if not callable(polar):
        raise TypeError("polar must be callable")
    model = _loss_model(loss_model)
    if fallback not in FALLBACKS:
        raise ValueError(f"fallback must be one of {list(FALLBACKS)}")
    hub, tip = _loss_extents(outer_shape, model)
    viscosity = operating_point.inflow.dynamic_viscosity_pa_s
    if pressure is not None and viscosity is None:
        raise ValueError("chordwise pressure needs the inflow's dynamic viscosity")
    axial_speeds, tangential_speeds = operating_point.station_speeds(len(outer_shape.r_m))

    rows = []
    histories: list[np.ndarray] = []
    for z, chord, twist, name, axial, tangential in zip(
        outer_shape.r_m,
        outer_shape.chord_m,
        outer_shape.twist_deg,
        outer_shape.aerofoil,
        axial_speeds,
        tangential_speeds,
        strict=True,
    ):
        with stage("bem", "station") as rec:
            try:
                row, iterations, history = _solve_station(
                    radius=z,
                    chord=chord,
                    twist_deg=twist,
                    aerofoil=name,
                    axial_speed=axial,
                    tangential_speed=tangential,
                    operating_point=operating_point,
                    polar=polar,
                    loss_model=model,
                    hub_radius=hub,
                    tip_radius=tip,
                    fallback=fallback,
                )
            except RuntimeError as exc:
                taken = getattr(exc, "iterations", None)
                if isinstance(taken, int) and not isinstance(taken, bool):
                    rec.set("iterations", taken)
                raise
            rec.set("iterations", iterations)
        rows.append(row)
        histories.append(history)
    columns = list(zip(*rows, strict=True))
    values = [np.asarray(column, dtype=np.float64) for column in columns[:14]]
    flags = [np.asarray(column, dtype=bool) for column in columns[14:16]]
    reynolds = None
    curves: tuple[CpCurve, ...] = ()
    if viscosity is not None:
        reynolds = (operating_point.inflow.density_kg_m3 * values[11]
                    * np.asarray(outer_shape.chord_m) / viscosity)
    if pressure is not None:
        assert reynolds is not None
        alpha = values[7]
        normal = values[12] * np.cos(alpha) + values[13] * np.sin(alpha)
        with stage("bem", "pressure"):
            curves = tuple(
                pressure.curve(name, math.degrees(float(al)), float(re), float(cn))
                for name, al, re, cn in zip(
                    outer_shape.aerofoil, alpha, reynolds, normal, strict=True))
    fractions = outer_shape.reference_chord_fraction
    reference = None if fractions is None else np.asarray(fractions, dtype=np.float64)
    return AerodynamicLoadCase(
        operating_point,
        r_m=values[0],
        lift_n_per_m=values[1],
        drag_n_per_m=values[2],
        pitch_moment_nm_per_m=values[3],
        force_X_n_per_m=values[4],
        force_Y_n_per_m=values[5],
        inflow_angle_rad=values[6],
        angle_of_attack_rad=values[7],
        axial_induction=values[8],
        tangential_induction=values[9],
        loss_factor=values[10],
        loss_model=model,
        convergence_history=tuple(histories),
        relative_speed_m_s=values[11],
        lift_coefficient=values[12],
        drag_coefficient=values[13],
        used_fallback=flags[0],
        free_stream=flags[1],
        fallback=fallback,
        reynolds=reynolds,
        pressure=curves,
        reference_chord_fraction=reference,
    )


def _solve_station(
    *,
    radius: float,
    chord: float,
    twist_deg: float,
    aerofoil: str,
    axial_speed: float,
    tangential_speed: float,
    operating_point: OperatingPoint,
    polar: SectionPolar,
    loss_model: str,
    hub_radius: float | None,
    tip_radius: float | None,
    fallback: str,
) -> tuple[tuple[float | bool, ...], int, np.ndarray]:
    """Return one station row, the iteration count, and the induction history.

    The history has one row per iterate: axial induction, tangential
    induction and the residual ``max(|a* - a|, |a'* - a'|)``. A parked or
    free-stream station has no iterates.
    """

    omega = operating_point.rotor_speed_rad_s
    problem = _Problem(
        radius=radius,
        chord=chord,
        twist_deg=twist_deg,
        aerofoil=aerofoil,
        speed=axial_speed,
        in_plane=omega * radius + tangential_speed,
        density=operating_point.inflow.density_kg_m3,
        pitch_deg=operating_point.pitch_deg,
        n_blades=operating_point.n_blades,
        polar=polar,
        loss_model=loss_model,
        hub_radius=hub_radius,
        tip_radius=tip_radius,
    )
    empty = np.zeros((0, 3), dtype=np.float64)
    parked = omega == 0.0
    if parked or problem.speed <= 0.0 or problem.in_plane <= 0.0:
        # No induction: the free stream in the section plane.
        if math.hypot(problem.speed, problem.in_plane) < _VANISHED_SPEED:
            raise _vanished_wind(radius, 0.0, 0.0)
        station = _momentum_step(problem, 0.0, 0.0, balance=False)
        return _row(radius, station, used_fallback=False, free_stream=not parked), 0, empty

    solved, iterations, history, error = _iterate(problem)
    if solved is not None and not _solves_residual(solved, problem):
        # The iteration can settle on a = 1 (φ = 0, no axial wind) or on
        # a' = -1: stationary points of the map that are not BEM solutions.
        solved = None
        error = _not_a_solution(problem.radius, history)
        error.iterations = iterations  # type: ignore[attr-defined]
    if fallback == FALLBACK_NING and solved is None:
        phi, a, a_prime = solve_ning(_ning_problem(problem))
        del phi
        ning = _momentum_step(problem, a, a_prime, balance=False)
        return _row(radius, ning, used_fallback=True, free_stream=False), iterations, history
    if error is not None:
        raise error
    assert solved is not None
    return _row(radius, solved, used_fallback=False, free_stream=False), iterations, history


@dataclass(frozen=True)
class _Problem:
    """One station: its section, the free stream it sees, and the model."""

    radius: float
    chord: float
    twist_deg: float
    aerofoil: str
    speed: float  # axial free stream
    in_plane: float  # Ω r plus the in-plane free stream
    density: float
    pitch_deg: float
    n_blades: int
    polar: SectionPolar
    loss_model: str
    hub_radius: float | None
    tip_radius: float | None


def _iterate(
    problem: _Problem,
) -> tuple[_Station | None, int, np.ndarray, RuntimeError | None]:
    """The half-step fixed-point iteration on ``(a, a')``.

    Returns the solved station or the error that stopped it, with the
    iteration count and history either way.
    """

    a = 0.0
    a_prime = 0.0
    iterations = 0
    history: list[tuple[float, float, float]] = []

    def done(station: _Station | None, error: RuntimeError | None
             ) -> tuple[_Station | None, int, np.ndarray, RuntimeError | None]:
        if error is not None:
            error.iterations = iterations  # type: ignore[attr-defined]
        return station, iterations, np.asarray(history, dtype=np.float64).reshape(-1, 3), error

    for iterations in range(1, _MAX_ITERATIONS + 1):
        try:
            step = _momentum_step(problem, a, a_prime)
        except RuntimeError as exc:
            return done(None, exc)
        residual = max(abs(step.a_target - a), abs(step.a_prime_target - a_prime))
        history.append((step.a_target, step.a_prime_target, residual))
        if residual < _TOLERANCE:
            # (1, -1) is a fixed point with no relative wind. The step that
            # proposes it is evaluated just off that point, so the guard
            # inside the step does not see the wind the targets would return.
            axial = problem.speed * (1.0 - step.a_target)
            tangential = problem.in_plane * (1.0 + step.a_prime_target)
            if math.hypot(axial, tangential) < _VANISHED_SPEED:
                return done(None, _vanished_wind(
                    problem.radius, step.a_target, step.a_prime_target))
            return done(step, None)
        a = a + 0.5 * (step.a_target - a)
        a_prime = a_prime + 0.5 * (step.a_prime_target - a_prime)
    return done(None, RuntimeError(
        f"blade-element momentum did not converge at r = {problem.radius}"))


def _not_a_solution(radius: float, history: np.ndarray) -> RuntimeError:
    """The iteration settled on a stationary point that does not solve BEM."""

    failed = RuntimeError(
        f"blade-element momentum settled on a point that is not a solution at r = {radius}")
    failed.radius = radius  # type: ignore[attr-defined]
    if history.size:
        failed.axial_induction = float(history[-1, 0])  # type: ignore[attr-defined]
        failed.tangential_induction = float(history[-1, 1])  # type: ignore[attr-defined]
    return failed


def _solves_residual(station: _Station, problem: _Problem) -> bool:
    """A converged iterate is a BEM solution in the windmill state.

    Ning's residual vanishes there. ``φ`` must lie in ``(0, π/2)``: ``φ = 0``
    is the ``a = 1`` stationary point and ``φ ≥ π/2`` the ``a' ≤ -1`` one.
    """

    phi = station.inflow_angle
    if not 0.0 < phi < 0.5 * math.pi:
        return False
    residual = windmill_residual(phi, _ning_problem(problem))
    return math.isfinite(residual) and abs(residual) < _RESIDUAL_LIMIT


def _ning_problem(problem: _Problem) -> NingStation:
    offset = math.radians(problem.twist_deg + problem.pitch_deg)

    def coefficients(phi: float) -> tuple[float, float]:
        cl, cd, _ = _coefficients(problem.polar, problem.aerofoil, phi - offset)
        return cl, cd

    def loss(phi: float) -> float:
        return _loss_factor(problem.loss_model, problem.radius, phi, problem.n_blades,
                            problem.hub_radius, problem.tip_radius)

    return NingStation(
        radius=problem.radius,
        solidity=problem.n_blades * problem.chord / (2.0 * math.pi * problem.radius),
        axial_speed=problem.speed,
        in_plane_speed=problem.in_plane,
        coefficients=coefficients,
        loss_factor=loss,
        buhl=problem.loss_model == LOSS_PRANDTL_BUHL,
    )


def _row(radius: float, solved: _Station, *, used_fallback: bool, free_stream: bool
         ) -> tuple[float | bool, ...]:
    return (
        radius,
        solved.lift,
        solved.drag,
        solved.pitch_moment,
        solved.force_X,
        solved.force_Y,
        solved.inflow_angle,
        solved.angle_of_attack,
        solved.a_target,
        solved.a_prime_target,
        solved.loss_factor,
        solved.relative_speed,
        solved.cl,
        solved.cd,
        used_fallback,
        free_stream,
    )


@dataclass(frozen=True)
class _Station:
    lift: float
    drag: float
    pitch_moment: float
    force_X: float
    force_Y: float
    inflow_angle: float
    angle_of_attack: float
    a_target: float
    a_prime_target: float
    loss_factor: float
    relative_speed: float
    cl: float
    cd: float


def _vanished_wind(
    radius: float, axial_induction: float, tangential_induction: float
) -> RuntimeError:
    """The induction at ``radius`` cancelled the relative wind.

    The message stays ``relative velocity vanished at r = ...``. Axial and
    tangential induction, and the radius, stay on the error so the failed
    station is still identifiable. Callers do not receive a load.
    """

    failed = RuntimeError(f"relative velocity vanished at r = {radius}")
    failed.radius = radius  # type: ignore[attr-defined]
    failed.axial_induction = axial_induction  # type: ignore[attr-defined]
    failed.tangential_induction = tangential_induction  # type: ignore[attr-defined]
    return failed


def _momentum_step(problem: _Problem, a: float, a_prime: float, *,
                   balance: bool = True) -> _Station:
    """Loads at induction ``(a, a')`` and the induction they imply.

    ``in_plane`` is ``Ω r`` plus the in-plane free stream; the tangential
    induction scales all of it, as ``Ω r`` alone without yaw.
    """

    axial = problem.speed * (1.0 - a)
    tangential = problem.in_plane * (1.0 + a_prime)
    if math.hypot(axial, tangential) < _VANISHED_SPEED:
        raise _vanished_wind(problem.radius, a, a_prime)
    inflow_angle = math.atan2(axial, tangential)
    angle_of_attack = inflow_angle - math.radians(problem.twist_deg + problem.pitch_deg)
    cl, cd, cm = _coefficients(problem.polar, problem.aerofoil, angle_of_attack)

    sin_phi = math.sin(inflow_angle)
    cos_phi = math.cos(inflow_angle)
    solidity = problem.n_blades * problem.chord / (2.0 * math.pi * problem.radius)
    normal = cl * cos_phi + cd * sin_phi
    tangent = cl * sin_phi - cd * cos_phi
    factor = _loss_factor(problem.loss_model, problem.radius, inflow_angle, problem.n_blades,
                          problem.hub_radius, problem.tip_radius)
    if not balance:
        a_target, a_prime_target = a, a_prime  # parked or free stream: no momentum balance
    else:
        a_target, a_prime_target = _induction_targets(
            problem.radius, solidity, sin_phi, cos_phi, normal, tangent, factor,
            problem.loss_model)

    relative_squared = axial * axial + tangential * tangential
    dynamic_pressure = 0.5 * problem.density * relative_squared
    lift = dynamic_pressure * problem.chord * cl
    drag = dynamic_pressure * problem.chord * cd
    # In the rotor plane: edgewise along the relative wind from rotation,
    # flapwise along the axial inflow.
    edge_rotor = drag * cos_phi - lift * sin_phi
    flap_rotor = drag * sin_phi + lift * cos_phi
    # Positive pitch turns B's +Y (leading edge to trailing edge) toward +X.
    cosine = math.cos(math.radians(problem.pitch_deg))
    sine = math.sin(math.radians(problem.pitch_deg))
    force_Y = cosine * edge_rotor + sine * flap_rotor
    force_X = -sine * edge_rotor + cosine * flap_rotor
    return _Station(
        lift=lift,
        drag=drag,
        pitch_moment=dynamic_pressure * problem.chord * problem.chord * cm,
        force_X=force_X,
        force_Y=force_Y,
        inflow_angle=inflow_angle,
        angle_of_attack=angle_of_attack,
        a_target=a_target,
        a_prime_target=a_prime_target,
        loss_factor=factor,
        relative_speed=math.sqrt(relative_squared),
        cl=cl,
        cd=cd,
    )


def _induction_targets(
    radius: float,
    solidity: float,
    sin_phi: float,
    cos_phi: float,
    normal: float,
    tangent: float,
    factor: float,
    loss_model: str,
) -> tuple[float, float]:
    """Axial and tangential induction from the blade-element loading.

    The default annular balance is unchanged. Prandtl multiplies the momentum
    annulus by ``F``. Buhl replaces the axial induction when ``k > 2/3``.
    """

    swirl_denominator = 4.0 * factor * sin_phi * cos_phi - solidity * tangent
    if abs(swirl_denominator) < 1e-14:
        raise RuntimeError(f"momentum balance is singular at r = {radius}")
    a_prime = solidity * tangent / swirl_denominator
    if loss_model == LOSS_PRANDTL_BUHL:
        axial_weight = 4.0 * factor * sin_phi * sin_phi
        if abs(axial_weight) < 1e-14:
            raise RuntimeError(f"momentum balance is singular at r = {radius}")
        k = solidity * normal / axial_weight
        a = axial_induction(k, factor, buhl=True)
    else:
        axial_denominator = 4.0 * factor * sin_phi * sin_phi + solidity * normal
        if abs(axial_denominator) < 1e-14:
            raise RuntimeError(f"momentum balance is singular at r = {radius}")
        a = solidity * normal / axial_denominator
    if not math.isfinite(a) or not math.isfinite(a_prime):
        raise RuntimeError(f"momentum balance is singular at r = {radius}")
    return a, a_prime


def _loss_factor(
    loss_model: str,
    radius: float,
    inflow_angle: float,
    n_blades: int,
    hub_radius: float | None,
    tip_radius: float | None,
) -> float:
    if loss_model == LOSS_NONE:
        return 1.0
    if hub_radius is None or tip_radius is None:
        raise ValueError("Prandtl tip and hub loss needs hub_radius_m and tip_radius_m")
    return prandtl_factor(radius, inflow_angle, n_blades, hub_radius, tip_radius)


def _loss_model(value: str) -> str:
    if value not in LOSS_MODELS:
        raise ValueError(f"loss_model must be one of {list(LOSS_MODELS)}")
    return value


def _loss_extents(shape: OuterShape, loss_model: str) -> tuple[float | None, float | None]:
    if loss_model == LOSS_NONE:
        return shape.hub_radius_m, shape.tip_radius_m
    if shape.hub_radius_m is None or shape.tip_radius_m is None:
        raise ValueError("Prandtl tip and hub loss needs hub_radius_m and tip_radius_m")
    return shape.hub_radius_m, shape.tip_radius_m


def _extents(
    hub: float | None, tip: float | None, z: tuple[float, ...],
) -> tuple[float | None, float | None]:
    if hub is None and tip is None:
        return None, None
    if hub is None or tip is None:
        raise ValueError("hub_radius_m and tip_radius_m must be set together")
    hub_m = _finite("hub radius", hub)
    tip_m = _finite("tip radius", tip)
    if hub_m <= 0.0:
        raise ValueError("hub radius must be positive")
    if tip_m <= hub_m:
        raise ValueError("tip radius must be greater than hub radius")
    if any(radius < hub_m or radius > tip_m for radius in z):
        raise ValueError("z must lie between the hub radius and the tip radius")
    return hub_m, tip_m


def _coefficients(polar: SectionPolar, aerofoil: str, alpha: float) -> tuple[float, float, float]:
    coeffs = polar(aerofoil, alpha)
    try:
        cl, cd, cm = coeffs
    except (TypeError, ValueError) as exc:
        raise ValueError("polar must return Cl, Cd, Cm") from exc
    return _finite("Cl", cl), _finite("Cd", cd), _finite("Cm", cm)


def _finite(name: str, value: float) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite")
    return number
