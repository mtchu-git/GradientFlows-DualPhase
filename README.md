# GradientFlows-DualPhase

MATLAB code accompanying

> Moody T. Chu, *A Dual-Phase Framework for Gradient Flows: Contractive Tracking and Accelerated Convergence*, BIT Numerical Mathematics (under revision; add volume, year and DOI when available).

The code integrates gradient flows `dx/dt = -∇f(x)` toward a stationary point in two ways:

1. **Tracking phase** – MATLAB's stiff ODE integrators (`ode23s`, `ode15s` with BDF or NDF) applied to the flow, with event-based termination.
2. **Accelerated phase** – *pseudo-transient continuation*: one Newton step of a BDF method of order p = 1,…,5 per iteration, with the switched-evolution-relaxation (SER) step-size rule `ε_k = ε_{k-1}·‖g_{k-1}‖/‖g_k‖`, where `g = ∇f`.

It also contains exploratory Nordsieck-form variants (non-transformable; see the appendix of the paper).

## Requirements

* MATLAB R2025b, with the **Symbolic Math Toolbox** (base MATLAB otherwise).
* The Symbolic Math Toolbox is needed only when you answer `y` to the "generate the derivative information" prompt. That step writes `original_f.m`, `gradient_f.m` and `hessian_f.m`.

## Layout

```
matlab/     active scripts and the generated derivative files
archive/    older copies and scratch scripts, kept for reference
data/       Test_Statistics.xlsx  (raw run log of the experiments)
```

Keep everything in `matlab/` in one folder: the drivers call the generated `original_f`, `gradient_f` and `hessian_f` through the MATLAB path.

### `matlab/`

| File | Purpose |
|---|---|
| `pseudo_transient.m` | BDF-SER pseudo-transient continuation, orders p = 1,…,5 (loop is hard-coded `for p = 1:5`). Start-up by `ode23s` on [0, 1e-2], then ε is set from the last p step sizes. Stops at `‖∇f‖ < 1e-9` or step `< 1e-12`. |
| `gradient_test.m` | Benchmark driver. `use_method = 'ode'` runs `ode15s` (or `ode23s`, commented in the source) with events; `use_method = 'pseudo'` runs BDF1 pseudo-transient. Random starting points use `rng(12121981)`. |
| `nordsieck.m` | Nordsieck form of BDF2, pseudo-transient (appendix experiment). |
| `nordsieck_01.m` | NDF-based Nordsieck forms, orders up to 6. |
| `nordsieck_02.m` | BDF-based Nordsieck order 2 without `h` in the Nordsieck vector. |
| `BDF_scheme.m` | Scratch script: BDF weights ζ and an eigenvalue check of the Nordsieck-BDF2 Newtonization. |
| `test_functions.m` | Generates `original_r.m`, gradient and Hessian symbolically for the combustion problem. |
| `original_f.m`, `gradient_f.m`, `hessian_f.m` | Generated objective, gradient, Hessian. **As shipped they correspond to the Powell badly scaled function (`tucs_03`, 2-D)** and are overwritten whenever `generator = 'y'`. |
| `original_r.m` | Generated residual for the combustion problem (the function inside is named `original_f`). |

### `archive/`

`gradient_test_backup.m`, `gradient_test_copy.m`, `pseudo_transient_copy.m` (earlier versions of the drivers) and `test_refine.m` (demo of the `ode15s` `Refine` option).

## Test problems

Set the variable `example` near the top of a script. **The numbering differs between scripts**:

| Problem (paper, Section 6) | `pseudo_transient.m`, `gradient_test.m` | `*_copy.m`, `*_backup.m`, `nordsieck*.m` |
|---|---|---|
| Chemical equilibrium system, combustion (CES), m = 5 | `example_03` | `example_01` |
| Steady-state reaction rate equations (SSRRE), m = 6 | `example_04` | `example_02` |
| Circuit design problem (CDP), m = 9 | `example_05` | `example_03` |
| Powell badly scaled function (PBSF), n = 2 | `tucs_03` | – |
| Rosenbrock function | `tucs_01` | – |
| Müller–Brown surface | `example_01` | – |

`pseudo_transient.m` also contains `peaks` and `linear_system` test cases. Check the `switch` block at the top of a script before running it.

## How to run

```matlab
cd matlab
pseudo_transient      % edit `example` first; answer the prompts
gradient_test         % edit `example` and `use_method` first
```

Both scripts are interactive. They ask:

* *Generate the derivative information?* – answer `n` to use the existing `original_f/gradient_f/hessian_f`, or `y` to regenerate them symbolically for the selected problem (slow).
* the initial `ε` (in `pseudo_transient.m`; the start-up phase then overrides it) and, in `gradient_test.m`, a tolerance and a stopping time `tstop`.

`data/Test_Statistics.xlsx` lists, for each problem, method, order, tolerance, random seed, and the counts of successful steps, failed attempts, function evaluations, partial derivatives, LU decompositions and linear solves.

## Known limitations

* **The sSER step-size heuristic (Barzilai–Borwein estimates, stability angle) is not in this repository.** The scripts here implement plain SER. They do not reproduce the sSER experiments of Section 6.2.
* The code is research code and was uploaded as it stood. In particular:
  * `pseudo_transient.m` has an active `pause` after `Xrecord = X` (line ~268), and the Nordsieck scripts and archived copies have debugging `pause` statements.
  * `BDF_scheme.m` line 20, `[N,D]=rat(w);`, uses `w`, which is not defined.
  * `test_functions.m` uses `r` both as a scalar and as a symbolic vector.
  * `gradient_test.m` builds `Derivative_comparison = [derivative,old_gradient]`, but `derivative` is not defined there.
  * `nordsieck.m` contains the author's note that a step size may be wrong at lines 304–305.
* Results were not re-run when this package was assembled.

## License

Released under the [MIT License](LICENSE).

## Contact

Moody T. Chu, Department of Mathematics, North Carolina State University.
