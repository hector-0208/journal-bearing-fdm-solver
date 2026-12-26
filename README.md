# Finite journal bearing solver

This Python solver uses finite differences and projected Gauss–Seidel iteration to solve the steady 2D Reynolds equation. It computes dimensionless film pressure, load capacity and attitude angle for a finite journal bearing.

<p align="center">
  <img src="assets/pressure_distribution.png" width="49%" alt="Midplane pressure peaks just before pi and reaches zero just after pi for L/D 0.5 and eccentricity ratio 0.9">
  <img src="assets/load_capacity.png" width="49%" alt="Dimensionless load increases with eccentricity ratio for all three bearing lengths, shown on a logarithmic scale">
</p>

## Verification

The [15-case results table](assets/results.md) uses **88 × 22 nodes** and an absolute update tolerance of **10⁻⁵**. The sweep covers L/D = 0.5, 1 and 2 at ε = 0.1, 0.3, 0.5, 0.7 and 0.9.

| Check | Observed result |
| --- | --- |
| Nonnegative pressure and zero gauge pressure at all edges | Minimum 0 in all 15 fields |
| Symmetry about z = 0.5 | Largest absolute difference between mirrored nodes was 3.72 × 10⁻⁵ |
| Increasing load with eccentricity | All 12 successive load differences were positive |
| Original example at L/D = 0.5 and ε = 0.9 | Peak pressure 4.071502, load 1.707700, attitude 23.46° |

The forward sweep leaves a small asymmetry at finite tolerance. Tightening the tolerance to 10⁻⁸ reduced the example's mirror error from 3.62 × 10⁻⁵ to 3.66 × 10⁻⁸. These checks establish numerical consistency. Experimental validation and grid independence remain open.

## Run the study

From the repository root, run the following commands in a Python environment. The examples were tested with Python 3.12.

```bash
python -m pip install -r requirements.txt
python main.py --grid 88 22 --tol 1e-5 --save-dir assets --no-show
python -m pytest -q
```

- `--grid M N` counts circumferential and axial nodes, including both endpoints. The default is `88 22`.
- `--tol` sets the stopping threshold for the largest absolute pressure update in a sweep. The default is `1e-5`.
- `--save-dir` selects the output directory. Each run creates it if needed and replaces `pressure_distribution.png`, `load_capacity.png` and `results.md` there. Both PNGs use 200 dpi. The default is `assets`.
- `--no-show` selects Matplotlib's noninteractive Agg backend. Without it, the script prints the table and saves all files before opening the plots.

## Numerical method

[The solver](bearing.py) stores pressure as `P[i, j]` with θ increasing from 0 to 2π along the first axis and normalized z increasing from 0 to 1 along the second. Both angular edges and both axial ends stay at zero gauge pressure. The film thickness is $\bar h = 1 + \epsilon\cos\theta$.

**Cavitation.** Each node takes the value `max(0, trial_pressure)` immediately, so its neighbors use the projected value in the same sweep. This approximates Reynolds/Swift–Stieber rupture. In the example, pressure remains positive at two angular nodes beyond π. A Half-Sommerfeld cutoff would suppress that entire half of the film. The solver does not explicitly impose a zero gradient at the rupture interface or track mass through the cavitated region. See the [boundary condition definitions in Section 1.1.1](https://catalogimages.wiley.com/images/db/pdf/9780470057216.excerpt.pdf#page=6).

**Convergence and outputs.** The update norm measures the change between sweeps, so it does not bound the discretization error. The solver raises an error if it reaches 30,000 sweeps without converging. For an even axial node count, the midplane plot averages the two central columns. Load integration always uses the full field.

SciPy's Simpson quadrature integrates along z first and θ second. With $W_x = \iint P\sin\theta\,dz\,d\theta$ and $W_y = -\iint P\cos\theta\,dz\,d\theta$, the solver reports $\bar W=\sqrt{W_x^2+W_y^2}$ and the angle from `atan2(W_x, W_y)` in degrees.

See the [derivation and results](docs/report.pdf) or [LaTeX source](docs/report.tex). For related work, see [Lund and Thomsen (1978)](https://jglobal.jst.go.jp/en/detail?JGLOBAL_ID=201002004619288392).

## License

[MIT](LICENSE)
