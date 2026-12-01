# Q-quadratic convergence of the centralized circumcentered-reflection method

Companion code, data, and figures for

> Y. Bello-Cruz, *Q-quadratic convergence of the centralized
> circumcentered-reflection method under a relative interior condition*,
> arXiv:2604.11450 (2026).

Everything is written in Julia and uses only the standard library. Two scripts
recompute every number quoted in the examples and in the numerical section of
the paper, compare each one with the printed value, and report PASS or FAIL.

## Layout

```
.
├── julia/
│   ├── ccrm.jl              # circumcenter, cCRM/MAP/DR operators, Dykstra, PASS/FAIL ledger
│   ├── verify_numerics.jl   # BigFloat checks of the worked examples (27 checks)
│   ├── run_experiments.jl   # cCRM vs MAP vs DR on the two test problems (13 checks)
│   └── Project.toml
├── data/
│   └── spectral_instance.txt    # ball center and starting point of the S^8 problem
├── results/
│   ├── history_ellipsoid.csv    # dist(z^k, X∩Y) for the three methods
│   ├── history_spectral.csv
│   ├── verify_numerics_output.txt   # full output of the two scripts
│   └── run_experiments_output.txt
├── figures/
│   ├── convergence_ellipsoid.svg / .png
│   └── convergence_spectral.svg / .png
└── paper/
    └── cCRM_revised.pdf         # arXiv version
```

## Running

```bash
julia julia/verify_numerics.jl    # about 10 s
julia julia/run_experiments.jl    # about 15 s; rewrites results/*.csv and figures/*.svg
```

Julia 1.6 or later; no packages to install. Each script exits with status 1 if
a check fails. The output files in `results/` were produced with Julia 1.13.4 on
x86-64 Linux.

`run_experiments.jl` writes the figures as SVG with a small built-in writer, so
no plotting package is needed. The PNG copies were rasterized from those SVG
files with CairoSVG (`cairosvg convergence_ellipsoid.svg -o convergence_ellipsoid.png -s 2.5`).

## What is checked

`verify_numerics.jl` works in `BigFloat` (256 bits; 2048 bits for the epigraph
example, which loses many digits to cancellation).

| Item in the paper | What the script does |
|---|---|
| Table 1, overlapping discs in a plane of R^3 | recomputes all 16 entries from `z0 = (√15/2, 4, 1/2)`; quadratic ratio settles at 0.5551 |
| Same example, nearest point | `dist(z^k, X∩Y) = ‖z^k − z̄‖` for `k = 0..6` |
| Same example, error bound | ratio `max(dist(·,X), dist(·,Y)) / dist(·, X∩Y)` along the trajectory (0.252 at `z^4`) and its minimum over circles around `z̄`, which tends to the modulus ω = 1/4 |
| Same example, contraction factor | `‖T z − P_X(z_C)‖ / dist = 0.742` |
| Descent inequality with constant 1/8 | 96 instances |
| Tangent-hyperplane estimate, factor 1/2 | ratio ≤ 1 and → 1 along the iterates |
| Epigraph example, β = 0 | the seven asymptotic coefficients for α ∈ {1.5, 2, 2.5, 3}; 120 full cCRM steps from (0.3, 0): the iterates stay on `{y = 0}`, agree with the closed formula, the ratio tends to 1 − 1/α, and the sequences for the halfplane and for the line coincide |

`run_experiments.jl` works in `Float64`.

| Item in the paper | Value reproduced |
|---|---|
| Ellipses, limit point and curvatures | z̄ = (2.017, 0.400), κ_X = 1.074, κ_Y = 0.215 |
| Ellipses, cCRM table | dist = 2.65, 1.74e-2, 3.01e-5, 8.59e-11; quadratic ratios 0.0025, 0.1000, 0.0945 |
| Ellipses, MAP | still at 4.2e-10 after 25 steps |
| Spectral problem in S^8, cCRM | starting distance 11.9; quadratic ratio 0.17; below 1e-13 after three steps |
| Spectral problem, MAP and DR | MAP reaches 1e-10 at step 9, DR at step 18 |

On the ellipse problem DR lands inside X∩Y at step 5 (the intersection has
interior in the plane), so there it finishes one step after cCRM; the script
prints this.

## Notes on reproducibility

* **Distances.** `dist(z, X∩Y)` is computed by projecting `z` onto the
  intersection with Dykstra's algorithm. Values below about 1e-14 are at the
  accuracy floor of that computation, and the scripts print no quadratic ratio
  once `dist^2` falls under it.
* **Spectral instance.** The ball center and the starting matrix are stored in
  `data/spectral_instance.txt` with 17 significant digits, so the experiment
  does not depend on any random number generator. The header of that file
  records how the two matrices were drawn.
* **DR.** The reported sequence is the governing one,
  `z ← z + P_Y(R_X z) − P_X z`.
* **Epigraph example in double precision.** The step is driven by quantities of
  order `x^(2α−1)`, so a `Float64` run loses the linear rate once
  `x^(2α−2)` drops below machine epsilon. This is why the check uses 2048 bits.

## Changes in version 1.1.0

* `circumcenter` used an absolute `eps()` inside a relative collinearity test
  and fell back to the centroid once the iterates were within about 1e-10 of
  the solution. The test is now scale invariant. Table 1 is reproduced through
  its last row (5.45e-22), and the `Float64` runs continue down to 1e-15.
* The spectral experiment reads a stored instance instead of drawing one from
  Julia's default generator, whose stream differs between Julia versions.
* MAP and DR are run alongside cCRM; histories and figures are written to disk.
* Every quoted number is compared with the paper and reported as PASS or FAIL.

## Citation

- Y. Bello-Cruz, *Q-quadratic convergence of the centralized
  circumcentered-reflection method under a relative interior condition*,
  arXiv:2604.11450 (2026).
- J. Bezanson, A. Edelman, S. Karpinski, V. B. Shah,
  *Julia: a fresh approach to numerical computing*, SIAM Rev. 59 (2017) 65–98.

## License

MIT. See [LICENSE](LICENSE).
