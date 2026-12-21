# Competition Rifle Ballistics

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Julia Version](https://img.shields.io/badge/julia-1.6+-blue.svg)](https://julialang.org)
[![Validation](https://github.com/fbastin/BallisticsGuide/actions/workflows/validation.yml/badge.svg)](https://github.com/fbastin/BallisticsGuide/actions/workflows/validation.yml)

A comprehensive mathematical library and toolset for long-range competition rifle ballistics, implemented in Julia. This project provides everything from basic unit conversions to high-fidelity 6-Degree-of-Freedom (6-DOF) trajectory simulations.

This repository is the companion code for the manual: ***"Competition Rifle Ballistics: A Comprehensive Mathematical Manual"***.

## 🚀 Overview

`CompetitionBallistics.jl` is designed for competitive shooters, handloaders, and ballistics researchers who require high-precision trajectory modeling and data-driven reloading analysis.

### Key Features

*   **3-DOF Trajectory Solver:** High-precision RK4 integrator accounting for gravity, drag, Coriolis effect (horizontal and vertical/Eötvös), and spin drift.
*   **6-DOF Rigid-Body Dynamics:** Advanced solver for angular motion (yaw, precession, nutation) and first-principles spin drift prediction.
*   **Atmospheric Modeling:** Full ICAO standard atmosphere with humidity corrections and density altitude calculations.
*   **Drag Models:** Support for G1/G7 standard tables with C²-continuous cubic spline interpolation, plus support for custom Doppler-radar measured drag profiles.
*   **Interior Ballistics:** Le Duc velocity/pressure models, barrel length corrections, and powder temperature sensitivity analysis.
*   **Reloading Analysis:** Tools for Satterlee ladder tests, chronograph statistics (ES/SD), vertical dispersion estimation, and BC estimation from dual-chronograph data.
*   **Interactive Web App:** A built-in Dash.jl dashboard for visual trajectory analysis.
*   **Pluto Tutorial:** A step-by-step interactive notebook for learning ballistic principles.

## 📂 Project Structure

```text
.
├── src/
│   ├── CompetitionBallistics.jl  # Core library module (Julia — the reference)
│   ├── CompetitionBallistics.js  # JavaScript port — the copy served by tireur.org
│   ├── app.jl                   # Dash.jl web application
│   └── BallisticsTutorial.jl     # Pluto.jl tutorial notebook
├── lessons/                     # Mini-lessons, one question each, solver run in the page
├── scripts/                     # Validation harness (parity, frozen reference)
├── data/ballistics/             # Frozen, provenance-stamped third-party reference
├── doc/
│   └── ballistics_manual.tex     # LaTeX source for the manual
├── LICENSE                      # MIT License
└── README.md                    # You are here
```

The two ports are kept in line by the validation harness — see
[Replaying the validation controls](#replaying-the-validation-controls). GitHub
Actions runs it on every push to `main` and every pull request that touches
`src/`, `scripts/`, `data/`, `lessons/` or the workflow itself.

## 🛠️ Installation & Setup

### Prerequisites

1.  **Julia:** Install Julia (v1.6 or later) from [julialang.org](https://julialang.org/downloads/).
2.  **Dependencies:** Open the Julia REPL and install the required packages:

```julia
using Pkg
Pkg.add(["Dash", "PlotlyJS", "Pluto", "Statistics", "Printf", "LinearAlgebra"])
```

## 📖 Usage

### Using the Library

To use the ballistics engine in your own Julia scripts:

```julia
include("src/CompetitionBallistics.jl")
using .CompetitionBallistics.ExteriorBallistics

# Define a shot (6.5 Creedmoor example)
params = ShotParameters(
    mass_grains = 140.0,
    caliber_in = 0.264,
    bc = 0.311,
    drag_model = :G7,
    muzzle_vel_fps = 2700.0,
    target_range_yd = 1000.0
)

# Solve and print a DOPE table
trajectory_table(params, step_yd=100)
```

### Running the Web App

Launch the interactive dashboard to visualize trajectories and compare bullets:

```bash
julia src/app.jl
```
Then open your browser at `http://localhost:8050`.

### Lessons

`lessons/` holds mini-lessons in French and English, each on one question a shooter
asks (the first: *what makes you miss at long range?*, the manual's error budget),
with the derivations, interactive figures and examples that run the JavaScript solver
in the page. They are static pages: serve the repository (`python3 -m http.server`)
and open `/lessons/`. Their tests recompute every number a lesson quotes and look for
it in the page:

```bash
node --test lessons/    # Node.js 20 or later
```

### Interactive Tutorial

For a guided walkthrough of the library's features, launch the Pluto notebook:

```julia
using Pluto
Pluto.run(notebook="src/BallisticsTutorial.jl")
```

## ✅ Replaying the Validation Controls

Five independent controls watch this library. None trusts the others — they are
built to catch *different* failure modes:

1. **Parity (Julia ↔ JavaScript)** — the two ports are separate hand-written
   implementations of the same manual. They are run on the same grid of inputs
   (121 cases over 29 functions, plus 45 reference data values, as of 2026-12-09;
   the script prints the current count) and compared at
   1e-9 relative tolerance. Catches port drift. `--selftest` perturbs one
   ballistic coefficient by 1 % and verifies the guard bites.
2. **Frozen third-party reference (JavaScript ↔ `py-ballisticcalc`)** — parity
   cannot see an error *shared by both ports* (this happened: identical
   supersonic drag tables, wrong above Mach 1.03, with perfect parity). The
   solver is therefore confronted with a frozen, provenance-stamped reference
   produced by the independent library `py-ballisticcalc` (3-DOF point-mass,
   RK4 engine): 15 cases, 174 points. A frozen file, not a live call — a
   reference hosted elsewhere is a revocable loan, not a fixture.
3. **Published manufacturer tables (JavaScript ↔ Hornady and Federal)** — the
   two previous controls compare calculations on inputs we chose. This one
   replays 519 trajectory tables that Hornady and Federal publish for 251
   factory loads, with *their* inputs: zero range, sight height, stated
   atmosphere, the drag model of the printed BC. It sees what a solver-to-solver
   comparison cannot: a convention held wrongly. Tolerances: 0.1 mil of drop
   (or 1 % of the drop) and of wind drift per point, 3 % of remaining velocity;
   on average, a velocity bias within ±0.2 % beyond 300 yd, which a BC off by 1 %
   breaks. Eight tables that contradict their own page (a sign error, or a table
   computed with another BC than the one printed, shown by both its drop and its
   velocity) are listed, with the reason, in a closed list. These tables are
   computed by their makers: they validate code and conventions, not accuracy in
   the field.
4. **Analytic cases and convergence** — standard atmosphere density, speed of
   sound, barometric pressure, zero-angle search, form factor identities.
5. **Published derivations (SymPy)** — the other controls compare numbers; an
   algebra slip in a derivation (a factor 2, a sign, an exponent) moves no number
   the solver computes. The chains of reasoning the manual and the lessons ask the
   reader to follow — from the yaw equation to Miller's formula, from spin drift
   to √S_g, from the error budget to its root sum of squares — are redone in
   exact arithmetic, each anchored on the published text: a rewritten formula
   fails the check until the derivation is reread. `--selftest` injects a fault
   into each derivation (14 in all) and requires every one to be seen.

### Prerequisites

* **Julia** ≥ 1.6 (no extra packages: the controls only use the standard library)
* **Node.js** (any recent version)
* **Python 3** (standard library only), plus **SymPy 1.12** for
  `scripts/check_derivations.py` (`pip install sympy==1.12`)
* To *regenerate* the frozen reference (optional, deliberate): `pip install py-ballisticcalc`

### Running

```bash
git clone https://github.com/fbastin/BallisticsGuide
cd BallisticsGuide

# 1. parity between the two ports (fails on any drift)
python3 scripts/check_js_parity.py            # add --selftest to verify the guard bites

# 2. our JavaScript solver vs the frozen third-party reference
python3 scripts/check_ballistics_reference.py --selftest   # guard self-check
python3 scripts/check_ballistics_reference.py              # 15 cases, 174 points

# 3. our JavaScript solver vs 519 tables published by Hornady and Federal
python3 scripts/check_manufacturer_tables.py --selftest    # guard self-check
python3 scripts/check_manufacturer_tables.py               # 519 tables, 251 loads

# 4. the 6-DOF against McCoy's published cases (9.1, 9.2) and §10.11's linear theory,
#    with written tolerances; exits 1 on any departure (about ten seconds)
julia scripts/check_6dof_validation.jl --verbose
julia scripts/check_6dof_validation.jl --selftest   # guard self-check

# 5. every number quoted by the lessons, against the solver and the manual
node --test lessons/

# 6. the derivations of the manual and the lessons, in exact arithmetic (SymPy)
python3 scripts/check_derivations.py --selftest   # guard self-check
python3 scripts/check_derivations.py --verbose    # 8 derivations, 33 steps

# 7. (optional, deliberate) regenerate the frozen references — they are provenance-stamped
#    (source, version, date) and must not be refreshed casually:
python3 scripts/gen_ballistics_reference.py   # requires py-ballisticcalc
python3 scripts/gen_manufacturer_tables.py PATH/benchmark.csv   # checks the file's SHA-256
```

Checks 1–6 pass on a healthy checkout, and GitHub Actions runs them on
every push to `main` and every pull request that touches `src/`, `scripts/`,
`data/`, `lessons/`, `doc/` or the workflow. The `validation_*.jl` scripts at the root print the
longer comparisons behind check 4; they explain, they do not gate. If a divergence appears, the rule is:
**arbitrate against the published tables (McCoy, Litz) or measured data — never
align one implementation to the other.** The frozen reference is a second opinion,
not an oracle; two implementations can share the same error (ours did, for months).

## 📚 Mathematical Manual

The theoretical foundations, including all derivations for the 3-DOF and 6-DOF models, are detailed in the `doc/ballistics_manual.tex` file. You can compile this with `pdflatex` to generate the companion PDF.

## ⚖️ License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

One data file is not covered by it: `data/ballistics/manufacturer_tables.json` is
derived from the *Ballistic Calculator Accuracy Benchmark* v0.1.0
(<https://ballisticcalculator.com/benchmark>), licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); only its published
reference values and the inputs of each table are kept. The reference values are
published by Hornady Manufacturing and Federal Ammunition and cited table by table;
brand names belong to their owners.

---
*Created by Fabian Bastin (2026)*
