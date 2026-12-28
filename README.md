# NO — Nemertea Optimization: Structural Optimization Benchmarks

![Graphical abstract of Nemertea Optimization: each worm searches by taxis (chemotaxis, mechanotaxis with the one-fifth rule) until its own stagnation counter reaches S_c, then switches to a strike with an escape jump on a miss](docs/graphical_abstract.png)

MATLAB code for the discrete structural-optimization experiments in the
paper *Nemertea Optimization: a single-parameter bio-inspired metaheuristic
for global optimization and discrete structural design*.

## Contents

- `72-bar spatial truss structure/` — 16 design variables, 64-section pool
- `47-bar planar power line tower/` — 27 design variables, 64-section pool
- `160-bar spatial truss structure/` — 38 design variables, 42-section pool
- `3-bay 15-story frame structure/` — 11 design variables, 267 W-sections

Each folder is **self-contained**: the folder has its own copy of the
optimizers (NO, GO, IHGO), the statistical shims, the objective function,
the finite-element helpers, the driver, and the plotting script.

## Requirements

- MATLAB R2025b (the release used for the paper; recent releases should
  also work)
- No toolbox is required. Each folder contains base-MATLAB replacements
  `unifrnd.m`, `normrnd.m` and `ranksum.m` for the Statistics and Machine
  Learning Toolbox functions of the same names. Because MATLAB gives files
  in the current folder precedence over toolbox functions, these
  replacements are used **even if the toolbox is installed**; delete them
  from a folder to use the toolbox versions instead.

## Running

From a MATLAB prompt, in each benchmark folder:

    cd '72-bar spatial truss structure'
    compare_optimizers          % runs NO, GO (N=30), IHGO (N=30), 20 runs each
    run_GO_N20                  % runs GO at the paper-recommended N=20
    plot_GO_N_sensitivity       % produces Figures 6.2 and 6.3
    verify_designs              % (72-bar only) verifies the 389.3342 lb optimum

For the other three benchmarks, replace the script names:

    cd '47-bar planar power line tower'
    compare_optimizers_47bar
    run_GO_47bar_N20
    plot_GO_47bar_sensitivity

    cd '160-bar spatial truss structure'
    compare_optimizers_160bar
    run_GO_160bar_N20

    cd '3-bay 15-story frame structure'
    compare_optimizers_frame
    run_GO_frame_N20

Each script writes a summary `.txt` file and (optionally) `.mat` and `.png`
outputs in the current folder. The paper's Tables 6.3–6.6, Figures 6.1–6.12
and Supplementary Tables S11–S22 are regenerated from these outputs.

## Conventions used in the paper

| Benchmark | dim | MaxFEs | Population | Constraint handling |
|---|---:|---:|---:|---|
| 72-bar truss | 16 | 3 990 | GO 20, IHGO/NO 30 | stress ±25 ksi, displacement ±0.25 in |
| 47-bar tower | 27 | 12 000 | GO 20, IHGO/NO 30 | stress 20/15 ksi + Euler buckling |
| 160-bar truss | 38 | 15 000 | GO 20, IHGO/NO 30 | stress ±40 ksi + local buckling, disp ±2.0 in |
| 3-bay frame | 11 | 20 000 | GO 20, IHGO/NO 30 | AISC-LRFD interaction + drift 1/300 |

All configurations: 20 independent runs per (algorithm, benchmark), random
seed 42 set once per algorithm; early termination when
|mean(f)/min(f) - 1| < 1e-5. A run whose best design is infeasible is
discarded and repeated (`reject_infeasible = true` in the drivers, at most
10 × 20 attempts per algorithm), so the reported statistics are over 20
feasible runs; the drivers record the number of attempts and rejections.

The penalty coefficient of the 47-bar tower is e1 = 5.0 (`fobj.m`), instead
of e1 = 0.45 in the original IHGO code; the other three objective functions
are unchanged.

## Attribution

`GO.m`, `IHGO.m`, and the objective-function and finite-element files of
all four benchmarks (`fobj.m`, `pool.m`, `Stiffness_Matrix.m`, `Stresses.m`,
`Reduced_Force.m`, `Displacements.m`) are taken from the original
repository
    https://github.com/K-BiabaniHamedani/Improved-Hybrid-Growth-Optimizer
for the structural comparison. They are not covered by this repository's
licence. If you use them, please cite:

- Zhang et al. (2023), Growth Optimizer, *Knowledge-Based Systems* 261:110206
- Kaveh & Biabani Hamedani (2024), IHGO, *Computers & Structures* 303:107496

See `ATTRIBUTION.md` for the per-file provenance table.

## Related code

Numerical CEC benchmark experiments (Section 4) are in the companion
repository:
    https://github.com/MohammedQaraad/NO-Optimizer
    (archived at https://doi.org/10.5281/zenodo.25500003)

## Citation

If you use this code, cite the paper (to be inserted here).

## License

MIT for the files written for this study — see LICENSE and ATTRIBUTION.md.
