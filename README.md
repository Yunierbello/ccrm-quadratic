# Q-quadratic convergence of the centralized circumcentered-reflection method

Companion code, data and figures for

> Y. Bello-Cruz, *Q-Quadratic Convergence of the Centralized
> Circumcentered-Reflection Method*, revised version (December 2026) of
> manuscript JOTA-D-26-00769. An earlier version, with the title
> *... under a relative interior condition*, is arXiv:2604.11450 (2026).

The code is written in Julia and uses only the standard library. The scripts
recompute every number quoted in Sections 5 to 7 of the paper, compare each one
with the printed value and report PASS or FAIL; they exit with status 1 if a
check fails.

## Layout

```
.
├── julia/
│   ├── ccrm.jl               # circumcenter, one step of cCRM / MAP / DR, projection counter,
│   │                         # Dykstra's algorithm, PASS/FAIL ledger
│   ├── problems.jl           # projections: ellipse, ball, fixed-trace spectral set,
│   │                         # PSD cone, affine subspaces of symmetric matrices
│   ├── verify_numerics.jl    # BigFloat checks of the lemmas and examples (51 checks)
│   ├── run_experiments.jl    # Section 6: Problems A, B, C (15 checks), Tables 3-6, Figure 1
│   ├── problem_c_limits.jl   # Problem C: limits from the random starts, choice of z^0 (1 check)
│   └── Project.toml
├── data/
│   ├── spectral_instance.txt # Problem B: ball center and starting matrix (S^8)
│   └── sdp_instance.txt      # Problem C: A_1..A_4 and starting matrix (S^6)
├── results/
│   ├── history_{ellipses,spectral,sdp}.csv   # distance against number of projections
│   ├── cost_summary.csv                      # Table 6
│   └── *_output.txt                          # full output of the three scripts
├── figures/
│   └── convergence_{ellipses,spectral,sdp}.{svg,pdf,png}   # Figure 1
└── paper/
    ├── cCRM_JOTA_revised.tex
    └── cCRM_JOTA_revised.pdf
```

## Running

```bash
julia julia/verify_numerics.jl     # about 2 minutes
julia julia/run_experiments.jl     # about 7 minutes; rewrites results/*.csv and figures/*.svg
julia julia/problem_c_limits.jl    # a few seconds
```

Julia 1.6 or later; no packages to install. The files in `results/` were
produced with Julia 1.13.4 on x86-64 Linux (Intel Xeon, 2.1 GHz, one core).
The SVG figures are written by a small built-in writer; the PDF and PNG copies
were converted from them with CairoSVG.

## What is checked

`verify_numerics.jl` works in `BigFloat` with 512 bits (2048 bits for the
epigraph example with β = 0, which loses many digits to cancellation).

| Paper | Check |
|---|---|
| Example 5.1, two discs | Table 1; the nearest point is the corner; ω = 1/4 (bisector and circles of radius 1e-10, 1e-20, 1e-40); the three factors of Remark 3.1; the constant C = 1 of Theorem 3.1 and the factor 1.8 |
| Lemma 2.1, Lemma 2.8(a)-(c), [8, Lemma 2.5] | four-projection step = five-projection step; the descent inequalities; z_C ∈ X ∪ Y forces z_C ∈ X ∩ Y (discs, ellipses, and 84,600 random triples with balls, boxes and half-spaces) |
| Lemma 2.6 | exact for balls (no remainder); limsup ≤ 1 for an ellipse |
| Lemma 4.1 | T(z) ∈ Y for an ellipsoid and a line, and for the PSD cone and an affine subspace |
| Example 4.1 | curvature of the PSD cone at a rank-(n−1) matrix equals 1/λ_2 |
| Example 4.2 | Hessian of the second-order cone constraint; κ = 1/(√2‖ū‖); a cCRM run with exact distances, iterates in Y, quadratic quotients, observed constant below κ/(2ω) |
| Example 4.3(i) | relative curvature 1/((μ_1 − μ_2)√(1 − 1/n)) of the fixed-trace set |
| Equation (6) | curvature of an ellipse |
| Example 5.2, β = 0 | the seven expansion coefficients for α ∈ {1.5, 2, 2.5, 3}; iterates stay on {y = 0}; rate 1 − 1/α; the sequences for the half-plane and the line coincide |
| Example 5.2, β = 1/100 | quotients 3.62, 4.27, 4.30 for α = 1.5, 2, 3 |
| Section 7 | two ellipses in different planes of R^3: quotient 0.1471 |
| Section 6, Problem B | the factors of Remark 3.1 along the trajectory: 1.006, curvature seen by the step 5.39e4 (about κ_X/82), step ratio 1.35e-3 |
| Example 5.2, β = 1/100 | κ_X, ω and the constant κ_X/(2ω) = 9.63, 9.56, 9.05 of Theorem 4.1, above the observed constants |

`run_experiments.jl` runs cCRM in 512-bit arithmetic for Tables 3-5, and cCRM,
MAP and DR in `Float64` for Figure 1 and Table 6.

* Cost is counted in projections: 4 per cCRM iteration, 2 per MAP or DR
  iteration. For DR the reported point is the shadow `P_X z^k`, available
  after 2k + 1 projections.
* Problem A: distances to X ∩ Y are exact. Problems B and C: by Dykstra's
  algorithm, evaluated only when the lower bound `max(dist(z,X), dist(z,Y))`
  is below the tolerance, which gives the same stopping test as evaluating it
  at every iterate.
* Table 6 uses 1000 random starts for Problem A and 100 for Problems B and C;
  percentiles follow the nearest-rank rule; times exclude distance
  evaluations.

## Changes in version 2.0.0 (revision of December 2026)

* New problem files (`problems.jl`), Problem C (PSD cone and an affine
  subspace) and `problem_c_limits.jl`.
* Cost measured in projections and wall-clock time from random starts;
  previously in iterations from one start.
* DR is measured through its shadow sequence; version 1.x measured the
  governing sequence, which overstated its cost.
* All tables of quotients in 512-bit arithmetic.
* New checks for Examples 4.1-4.3 and the open question of Section 7.
* New checks of Lemma 2.8(b) (z_C in X or Y forces z_C in X and Y), of the
  factors of Remark 3.1 in Problem B, and of the constant of Theorem 4.1 in
  Example 5.2.
* Removed: the root-level copies of the scripts, the old ellipsoid figure and
  history, and the arXiv PDF.

## Changes in version 1.1.0

* `circumcenter` used an absolute tolerance inside a relative collinearity
  test and fell back to the centroid near the solution; the test is now scale
  invariant.
* The spectral instance is stored in `data/` instead of being drawn from the
  default random generator.

## Citation

- Y. Bello-Cruz, *Q-Quadratic Convergence of the Centralized
  Circumcentered-Reflection Method*, manuscript (2026); earlier version
  arXiv:2604.11450.
- J. Bezanson, A. Edelman, S. Karpinski, V. B. Shah, *Julia: a fresh approach
  to numerical computing*, SIAM Rev. 59 (2017) 65–98.

## License

MIT. See [LICENSE](LICENSE).
