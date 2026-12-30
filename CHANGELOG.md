# Changelog

All notable changes to this project are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- `finite_plate_added_mass` and its result `FinitePlateAddedMass`: the added mass of the blade's outline as one plate, with the water that flows along the span and round the tips, as matrices that serve every mode. It is an option; the strip coefficients are unchanged. R8 and V7 hold the theory and the checks against exact solutions and measured plates (#40, refs #39).
- `thickness_ratio` on `plate_added_inertia_per_length` and `finite_plate_added_mass` corrects the added pitch inertia of thick sections. A thin plate's is 13% too heavy at 24% thickness (WL-001). `finite_plate_added_mass` requires it, as one value or one per station; pass 0 for a flat plate (#44, #47, refs #42, #46).
- `edgewise_added_mass_per_length`: the added mass of a section moving along its chord, from its real outline. Without it edgewise frequencies in water come out too high, by 40 to 50% on a light hollow blade. It is a new function; nothing existing changes (#48, refs #45).
- `reference_chord_fraction` on `OuterShape` and `AerodynamicLoadCase`: the point on the chord where the force acts and which the nose-up pitch moment is about, one optional value per station. The load case carries what the outer shape was given. Left out, it is `None`, and no load changes (#PRNUM, refs #55).

### Deprecated

- `plate_added_inertia_per_length` without `thickness_ratio`. It still gives the flat plate's value and now warns; the argument is required from 0.5.0 (#47, refs #46).

### Fixed

- `edgewise_added_mass_per_length` refuses an outline that crosses itself; it gave a wrong number without an error (WL-002). R7, R8 and the README state how to use it, and that the whole-plate added mass reads 1 to 2% low in the first four bending modes of a real blade, not within 1% in three (#50, refs #49).
- R7, R8 and V7 state what thickness does in pitch and in bending, and where the whole-plate added mass applies. They also say how much added mass along the chord is left out. R8 had said that thickness hardly matters (WL-001) (#44, refs #42).

### Changed

- CI: the API check moves to guidelines b823667, so a corrected type hint no longer counts as a break (#54).
- The public API is checked by the suite's shared script (guidelines decision G-0031): `tests/golden/public-api.json` records every public name in full, and a pull request that removes or changes one needs the `breaking` label. The repository's own snapshot script and test are gone (#38).
- The numbers beside a published blade's name say where they come from, in `blade-numbers:` comments (#52).

## [0.3.0] - 2026-12-26

### Added

- The water loads of one blade: `plate_added_mass_per_length`, `plate_added_inertia_per_length`, `buoyancy_per_length` and `cavitation_margin`, with R7, V6 and U9. `SCOPE.md` widens from aerodynamics to the steady fluid loads on one blade; the matrices stay in the structural tools (#34, refs #33).
- `XfoilRunner` and `XfoilCache` are public top-level names, as the runner and cache `XfoilAnalysis` takes; they were reachable only from `bem.xfoil` (#28).
- The R and V manuals: R0 notation and bibliography, R1 the station balance, R2
  Ning's residual, R3 losses and the high-induction correction, R4 rotor totals, R5
  polars, R6 chordwise pressure, with V1 to V5 and two tests: a parked, pitched station
  in the blade frame and the continuity of the Viterna branch (#17).

### Changed

- CI: moves the shared test workflow to guidelines 2df95cc (decision G-0030, samhughes-fea/repository-guidelines#78), which carries the geometry kernel's CI speed-ups: one maths thread per pytest worker, better balanced workers, Python 3.11 before a merge and the other versions nightly, coverage on full runs only. (#31)
- The `slow`, `private_data` and `external` test markers of the shared testing standard are registered, with `--strict-markers`. The XFOIL test is marked `external`. (#16)
- Shared workflows re-pinned to guidelines 795bd94: the bug-log check also takes a bug log split into a folder of area pages (#26).

## [0.2.0] - 2026-12-05

The first tagged release; it collects everything to date.

### Added

- `tests/test_import_boundary.py`: the package imports no other tool and nothing but NumPy and the standard library, and its modules import down-only layers (#21).
- A public-API snapshot: `tests/golden/api.json` holds every public name and signature, `tests/test_api_snapshot.py` fails when one is removed or changed without a deprecation, and `python scripts/snapshots.py --update` rewrites it after a deliberate change (#21).
- A typing table in D1 (the whole package at mypy level 3); `disallow_incomplete_defs` is now set, as level 3 asks (#21).
- The D manual has a bug log, D6, as the shared standard asks (#18).
- Steady blade-element momentum load case: `aerodynamic_load_case` on an
  `OuterShape` and an `OperatingPoint` (#1, #2, #3).
- Prandtl tip and hub loss and Buhl's high-induction correction, as labelled loss
  models; loss factors and the induction iteration history on each station (#5, #6).
- Rotor states (parked, free stream, annular balance), Ning's fallback, sheared and
  yawed inflow, rotor totals, polars with Viterna extrapolation, XFOIL sweeps and
  chordwise pressure, with parity against the solver bem replaced (#8).
- The U and D manual, published to GitHub Pages (#10).
- The shared development standard: bem is a tool in layer 1 of the suite. Synced
  workflows (PR title and authorship, labels, the shared tests, CodeQL, release),
  issue forms, Dependabot, community files and the shared `AGENTS.md` block; the
  documentation audit (manifest 2027-q2); `SCOPE.md`, `CONTRIBUTING.md`,
  `RELEASING.md`, `CITATION.cff`, this changelog and README badges; ruff and mypy
  settings, docstring coverage, doctests and a link check (#12).

### Documentation

- `ARCHITECTURE.md` at the root draws the modules in their layers, the data flow from outer shape to load case and the import rules, as the guidelines' architecture standard asks; D2 includes it. U8 says what is public and holds the "Currently deprecated" table: the pre-B names `z_m`, `force_x_n_per_m` and `force_y_n_per_m`. The docs build renders Mermaid diagrams (`sphinxcontrib-mermaid` in the docs extra) (#22).

### Changed

- Shared standard re-pinned: AGENTS rule 14 (log a bug when you find it) and the `conventional / bug-log` check; this repository's own rules now number from 15 (#19).
- **Breaking:** section forces are reported in the kernel's blade frame B
  (`force_X_n_per_m` flapwise, `force_Y_n_per_m` edgewise, span `r_m`); the old
  names read as deprecated aliases (#9).
- The MIT licence is named in the PEP 639 form (#11).
- `__version__` in `bem` is the one home of the version; `pyproject.toml` reads it.
  Public text names no private repository (#12).
