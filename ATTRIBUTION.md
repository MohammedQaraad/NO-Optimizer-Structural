# Attribution

This repository contains code from a third-party source, listed below. The
MIT licence in `LICENSE` covers only the files written for this study. The
third-party files are included unchanged (except where noted) so that the
comparison can be reproduced; they remain the property of their authors.
The original repository does not state a licence.

## Files from the IHGO repository

Source: https://github.com/K-BiabaniHamedani/Improved-Hybrid-Growth-Optimizer

| File | Folders | Status |
|---|---|---|
| `GO.m` | all four | unchanged (copied from `Original GO/GO.m`) |
| `IHGO.m` | all four | unchanged (copied from `Proposed IHGO/IHGO.m`) |
| `fobj.m` | 72-bar, 160-bar, 3-bay frame | unchanged |
| `fobj.m` | 47-bar | modified: penalty coefficient e1 = 5.0 instead of 0.45; one duplicated assignment line removed; reformatted |
| `pool.m` | all four | unchanged |
| `Stiffness_Matrix.m`, `Stresses.m`, `Reduced_Force.m`, `Displacements.m` | 72-bar, 47-bar, 160-bar | unchanged |

Original papers to cite:

- Zhang, Q., Gao, H., Zhan, Z.-H., Li, J., & Zhang, H. (2023). Growth
  Optimizer: a powerful metaheuristic algorithm for solving continuous and
  discrete global optimization problems. *Knowledge-Based Systems*, 261,
  110206. https://doi.org/10.1016/j.knosys.2022.110206
- Kaveh, A., & Biabani Hamedani, K. (2024). A hybridization of growth
  optimizer and improved arithmetic optimization algorithm and its
  application to discrete structural optimization. *Computers &
  Structures*, 303, 107496. https://doi.org/10.1016/j.compstruc.2024.107496

## Files written for this study (MIT)

By Mohammed Qaraad (2026):

- `NO.m` — Nemertea Optimization, proposed in this work
- `unifrnd.m`, `normrnd.m`, `ranksum.m` — base-MATLAB replacements for the
  Statistics and Machine Learning Toolbox functions
- `compare_optimizers*.m`, `run_GO*_N20.m`, `plot_comparison*.m`,
  `plot_GO_*sensitivity.m`, `verify_designs.m` — drivers, plotting and
  verification scripts
