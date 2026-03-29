# RK-BUG integrator for matrix differential equations

This repository contains a MATLAB implementation of explicit Runge--Kutta methods and their corresponding RK-BUG integrators for matrix differential equations.

This code supports the preprint:

Fabio Nobile and Sébastien Riffaud,
*Robust high-order low-rank BUG integrators based on explicit Runge--Kutta methods*,
arXiv, DOI: 10.48550/arXiv.2502.07040.

The code was written to reproduce numerical experiments for several benchmark problems:
- Allen--Cahn equation,
- Lyapunov equation,
- discrete nonlinear Schrödinger-type equation (DNLS).

## Author

Sébastien Riffaud

## Copyright

Copyright (c) 2025 Sébastien Riffaud.

## License

This project is released under the MIT License. See the 'LICENSE' file for details.

## Contents

- 'main.m' runs a numerical experiment and produces an error plot.
- 'setup.m' builds the selected test problem, including the time grid, initial value, and right-hand side.
- 'rk.m' computes the full-order numerical solution with a fixed-step explicit Runge--Kutta method.
- 'rk_bug.m' computes the fixed-rank RK-BUG approximation of a fixed-step explicit Runge--Kutta method.
- 'butcher_tableaux.m' returns the Butcher coefficients of the supported Runge--Kutta schemes.
- 'augmented_bases.m' builds the augmented row and column spaces used in the RK-BUG integrator.
- 'truncate.m' compresses a low-rank factorization to a prescribed rank.
- 'time_error.m' computes the error between two trajectories over the whole time interval.
- 'allen_cahn.m', 'lyapunov.m', and 'dnls.m' define the right-hand sides of the benchmark problems.

## Supported Runge--Kutta methods

The following explicit Runge--Kutta schemes are available through 'butcher_tableaux.m':
- 'euler',
- 'midpoint',
- 'heun',
- 'heun3',
- 'ssp33',
- 'rk4',
- 'rkf5'.

Here, 'rkf5' denotes the fifth-order Runge--Kutta--Fehlberg method and is used as a high-accuracy reference solver.

## Getting started

1. Open MATLAB and add the repository folder to the path.
2. Edit the parameters in 'main.m' if needed:
   - 'testcase' for the benchmark problem,
   - 'scheme' for the Runge--Kutta method,
   - 'dt' for the tested time-step sizes,
   - 'rank' for the fixed ranks used by RK-BUG.
3. Run 'main.m'.

The script computes:
- a reference solution with the full-order solver,
- the full-order Runge--Kutta errors for several time steps,
- the fixed-rank RK-BUG errors for several time steps and ranks,
- a log-log convergence plot.
