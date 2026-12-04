# bem

Steady blade-element momentum for one blade: the outer shape, inflow, rotor speed and pitch in, an aerodynamic load case in the kernel's blade frame out, with the section polars and chordwise pressure it uses. No mesh, no structural stiffness and no rotor assembly.

The documentation follows the suite's shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md):
**U** says how to use the package and **D** records how it is developed. The
reference theory (R) and validation (V) manuals are added as the package grows.

How bem fits with the other tools of the suite, and what it must never hold, is
in the shared [repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)
and [architecture](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/architecture.md#across-the-suite)
standards; its layer is its entry in the guidelines'
[`repos.yml`](https://github.com/samhughes-fea/repository-guidelines/blob/main/repos.yml).

```{toctree}
:maxdepth: 2

u/index
d/index
```
