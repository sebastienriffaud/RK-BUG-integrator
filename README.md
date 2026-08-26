# High-order RK-BUG integrators for matrix differential equations

MATLAB implementation of explicit Runge--Kutta methods and their fixed-rank
Basis-Update & Galerkin (RK-BUG) counterparts for matrix differential
equations.

This code supports the paper:

Fabio Nobile and Sébastien Riffaud,
*High-Order BUG Dynamical Low-Rank Integrators Based on Explicit Runge--Kutta
Methods*, Journal of Scientific Computing **107**, 102 (2026),
[doi:10.1007/s10915-026-03317-5](https://doi.org/10.1007/s10915-026-03317-5).

If you use this code, please cite the article above. The code implements the
RK-BUG integrator (Algorithm 2) and numerical experiments for three numerical
experiments from Section 4: Allen--Cahn, Lyapunov, and discrete nonlinear
Schrödinger (DNLS).

## Contents

- `main.m` runs a convergence experiment and produces the figure.
- `setup.m` builds the selected test problem and time grid.
- `allen_cahn.m`, `lyapunov.m`, and `dnls.m` evaluates the semi-discret right-hand sides.
- `rk.m` computes the full-order Runge--Kutta solution.
- `rk_bug.m` computes the fixed-rank RK-BUG solution (Algorithm 2).
- `augmented_bases.m` constructs the augmented RK-BUG bases.
- `truncate.m` compresses a low-rank factorization to a prescribed rank.
- `butcher_tableaux.m` returns the Runge--Kutta coefficients.
- `time_error.m` evaluates the maximum trajectory error.

## Requirements

- MATLAB R2019b or newer (the code uses `arguments` blocks).
- No additional MATLAB toolboxes.

## Quick start

1. Open MATLAB and add the repository folder to the path.
2. Edit the parameters in `main.m` if needed:
   - `testcase` for the test problem,
   - `scheme` for the Runge--Kutta method,
   - `dt_list` for the time-step sizes,
   - `rank_list` for the fixed ranks used by RK-BUG.
3. Run `main.m`.

The script compares the full-order and RK-BUG trajectory errors for several
time steps and ranks.

Supported schemes are `euler`, `midpoint`, `heun`, `heun3`, `ssp33`, `rk4`,
and `rkf5`. The fifth-order RKF method is used as the reference solver in
`main.m`.

## Author

Sébastien Riffaud

## License

MIT License. Copyright (c) 2025 Sébastien Riffaud. See the `LICENSE` file for details.
