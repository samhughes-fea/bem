"""Added mass of a plate of finite span, with the flow along the span and round the tips.

:func:`bem.plate_added_mass_per_length` takes every chordwise strip as part of an
endless plate, so it counts too much water in bending, and more so in higher
modes. Here the whole plate, with the chord it has at each station, moves in
unbounded ideal fluid (:doc:`R8 </r/R8_finite_plate>`). The result is a matrix
over rows along the span, not a coefficient per unit span: the water moved at one
station depends on how the rest of the blade moves, so one matrix serves every mode.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

__all__ = ["FinitePlateAddedMass", "finite_plate_added_mass"]

FloatArray = npt.NDArray[np.float64]


@dataclass(frozen=True)
class FinitePlateAddedMass:
    """Added mass of one plate, as matrices over rows along its span.

    With ``w`` the velocity of the mid-chord normal to the plate and ``q`` the pitch
    rate about the mid-chord line, both read at ``span_m``, the fluid's kinetic
    energy is ``(w @ heave_kg @ w + q @ pitch_kg_m2 @ q) / 2``. Heave and pitch do not
    couple. A structural model whose rows of shape functions at ``span_m`` are ``N``
    adds ``N.T @ heave_kg @ N`` to its mass matrix.
    """

    span_m: FloatArray
    """Where the motion is read, from the first station to the last (n,); closer together near the ends."""
    heave_kg: FloatArray
    """Added mass between rows (n, n), symmetric: the force on row i for unit acceleration of row j."""
    pitch_kg_m2: FloatArray
    """Added pitch inertia between rows about the mid-chord line (n, n), symmetric."""
    strip_heave_kg: FloatArray
    """Added mass of each row by strip theory (n,), to compare with ``heave_kg``."""

    def heave_factor(self, shape: npt.ArrayLike) -> float:
        """Added mass in the bending shape ``shape`` over that of strip theory, both for the same motion.

        ``shape`` is the normal displacement at ``span_m``, to any scale. For a
        structural model that takes only a coefficient per unit span, the strip
        coefficient times this factor carries the right energy in that one mode;
        another mode has another factor.
        """
        w = np.asarray(shape, dtype=np.float64)
        if w.shape != self.span_m.shape or not np.all(np.isfinite(w)) or not np.any(w):
            raise ValueError(f"shape must hold {self.span_m.size} finite values, one per row, not all zero")
        return float(w @ self.heave_kg @ w / (self.strip_heave_kg @ w**2))


def _normal_velocity(points: FloatArray, corners: list[FloatArray]) -> FloatArray:
    """Velocity normal to the plate at each point for a unit potential jump on each panel, (R8.3).

    A panel of constant jump is a vortex ring on its edges; the sum is over its four straight sides.
    """
    velocity = np.zeros((len(points), len(corners[0])))
    for side in range(4):
        a = points[:, None, :] - corners[side][None]
        b = points[:, None, :] - corners[(side + 1) % 4][None]
        cross = a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
        ra, rb = np.hypot(a[..., 0], a[..., 1]), np.hypot(b[..., 0], b[..., 1])
        # Zero only on the line of a side of no length (a pointed tip) or, by chance, on the side's own line outside
        # it: cross is then zero too, and that side adds nothing.
        below = ra * rb * (ra * rb + np.sum(a * b, axis=-1))
        velocity += np.divide(cross * (ra + rb), below, out=np.zeros_like(cross), where=cross != 0.0)
    return velocity / (4.0 * np.pi)


def finite_plate_added_mass(density_kg_m3: float, span_m: npt.ArrayLike, chord_m: npt.ArrayLike, *,
                            thickness_ratio: npt.ArrayLike, rows: int = 48,
                            columns: int = 8) -> FinitePlateAddedMass:
    """Added mass of a flat plate of varying chord, with three-dimensional flow.

    ``chord_m`` at the increasing stations ``span_m`` gives the outline, linear
    between stations, on a straight mid-chord line; it may be zero at either end only.
    Both ends are free edges that water flows round. ``rows`` and ``columns`` are the
    panels along the span and across the chord; take 96 rows where the chord jumps.
    ``thickness_ratio``, the thickness over the chord from 0 to 1, is one value or one per
    station. It corrects ``pitch_kg_m2``: with 0 the pitch inertia is a flat plate's, 13 % too heavy for
    sections 24 % thick and wholly wrong at a round root. It leaves ``heave_kg`` as it
    is. Twist, sweep and what thickness does in bending are left out (R8, section 6).

    >>> plate = finite_plate_added_mass(1000.0, [0.0, 10.0], [1.0, 1.0], thickness_ratio=0.0)
    >>> tip_bends = (plate.span_m / 10.0) ** 2
    >>> round(plate.heave_factor(tip_bends), 2)
    0.88
    """
    rho = float(density_kg_m3)
    if not np.isfinite(rho) or rho < 0.0:
        raise ValueError(f"density_kg_m3 must be finite and >= 0, got {density_kg_m3!r}")
    span, chord = np.asarray(span_m, dtype=np.float64), np.asarray(chord_m, dtype=np.float64)
    if span.ndim != 1 or span.size < 2 or not np.all(np.isfinite(span)) or np.any(np.diff(span) <= 0.0):
        raise ValueError("span_m must hold at least two finite stations in increasing order")
    if chord.shape != span.shape or not np.all(np.isfinite(chord)):
        raise ValueError("chord_m must hold one finite chord per station of span_m")
    if np.any(chord < 0.0) or np.any(chord[1:-1] == 0.0) or not np.any(chord):
        raise ValueError("chord_m must be > 0, except that it may be zero at one end or both")
    thickness = np.asarray(thickness_ratio, dtype=np.float64)
    if thickness.ndim == 0:
        thickness = np.full_like(span, thickness)
    if thickness.shape != span.shape or not np.all((thickness >= 0.0) & (thickness <= 1.0)):
        raise ValueError("thickness_ratio must be one value from 0 to 1, or one per station of span_m")
    if rows < 2 or columns < 3:
        raise ValueError(f"rows must be at least 2 and columns at least 3, got {rows} and {columns}")

    length = span[-1] - span[0]
    # Edges and control points at the two sets of Chebyshev points: exact across the chord of an endless plate from 3 columns up.
    edge = span[0] + 0.5 * length * (1.0 - np.cos(np.pi * np.arange(rows + 1) / rows))
    row = span[0] + 0.5 * length * (1.0 - np.cos(np.pi * (np.arange(rows) + 0.5) / rows))
    side = -0.5 * np.cos(np.pi * np.arange(columns + 1) / columns)
    column = -0.5 * np.cos(np.pi * (np.arange(columns) + 0.5) / columns)

    edge_chord = np.interp(edge, span, chord)
    along = (row - edge[:-1]) / np.diff(edge)
    row_chord = edge_chord[:-1] * (1.0 - along) + edge_chord[1:] * along  # of the panels, whose sides are straight
    grid = np.stack(np.broadcast_arrays(edge[:, None], edge_chord[:, None] * side), axis=-1)
    corners = [c.reshape(-1, 2) for c in (grid[:-1, :-1], grid[1:, :-1], grid[1:, 1:], grid[:-1, 1:])]
    arm = (row_chord[:, None] * column).ravel()
    points = np.column_stack([np.repeat(row, columns), arm])
    area = np.outer(0.5 * (edge_chord[:-1] + edge_chord[1:]) * np.diff(edge), np.diff(side)).ravel()

    # Potential jumps for unit heave and unit pitch rate of each row in turn, then their pressure summed over each row.
    motion = np.repeat(np.eye(rows), columns, axis=0)
    jump = np.linalg.solve(_normal_velocity(points, corners), np.hstack([motion, arm[:, None] * motion]))
    centre = arm * np.cos(0.5 * np.pi / columns)  # of the panel, a little inside its control point
    heave = rho * (motion * area[:, None]).T @ jump[:, :rows]
    pitch = rho * (motion * (area * centre)[:, None]).T @ jump[:, rows:]
    # The plate's pitch inertia times (1 - t^2)^2, an ellipse's, taken half on each side to stay symmetric and positive.
    thin = 1.0 - np.interp(row, span, thickness) ** 2
    pitch *= np.outer(thin, thin)
    return FinitePlateAddedMass(
        span_m=row,
        heave_kg=0.5 * (heave + heave.T),
        pitch_kg_m2=0.5 * (pitch + pitch.T),
        strip_heave_kg=rho * np.pi * (0.5 * np.interp(row, span, chord)) ** 2 * np.diff(edge),
    )
