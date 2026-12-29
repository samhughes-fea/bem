# U8 · Stability and deprecation

## What is public

The public API is the names in `bem.__all__`, which the package's `__init__.py`
imports and the [API reference](../api/index.md) documents. A module path such as
`bem.load` and any name that starts with an underscore are internal and may change
without notice. Import from the package:

```python
from bem import OuterShape, OperatingPoint, aerodynamic_load_case
```

## Versions and deprecation

bem is before 1.0. A public name is deprecated for at least one release, with a
`DeprecationWarning` that names its replacement and the release that removes it,
before it is removed; a removal is listed under **Removed** in the changelog. The
shared rules are in
[API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)
and [versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md).

## Currently deprecated

| Name | Use instead | Removed in |
|---|---|---|
| `OuterShape.z_m`, `AerodynamicLoadCase.z_m` | `r_m`, the distance from the rotor axis | not set yet: at least one release after the first |
| `AerodynamicLoadCase.force_x_n_per_m` | `force_Y_n_per_m`: the old x is B's Y, edgewise toward the trailing edge | not set yet: at least one release after the first |
| `AerodynamicLoadCase.force_y_n_per_m` | `force_X_n_per_m`: the old y is B's X, flapwise toward the suction side | not set yet: at least one release after the first |
| `plate_added_inertia_per_length` without `thickness_ratio` | `thickness_ratio=`, the section's thickness over its chord; 0 for a flat plate | 0.5.0 |

The old names are read-only aliases from the move to the blade frame B (#9); reading
one warns. `plate_added_inertia_per_length` without a thickness
warns and returns the flat plate's value (#46). A row stays until the release in "Removed in" removes the name.
