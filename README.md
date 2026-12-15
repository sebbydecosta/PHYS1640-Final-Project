# Numerical Simulation and Chaos in the Planar Circular Restricted Three-Body Problem

Code and figures for the PHYS 1640 final project (Sebastian DeCosta, Professor Gouskos).
The project integrates the planar circular restricted three-body problem (CR3BP) and asks
how numerical error, orbit type, and chaos relate: error scaling of RK4 vs. adaptive RK45
(via conservation of the Jacobi constant), regular vs. chaotic trajectories, and
finite-time Lyapunov exponents.

> **Paper:** _link or citation to the final paper goes here_
> **Code release:** _link to the tagged GitHub release goes here_

## Contents

- [Physics model](#physics-model)
- [Setup](#setup)
- [Software versions and reproducibility](#software-versions-and-reproducibility)
- [Repository layout](#repository-layout)
- [Reproducing the figures](#reproducing-the-figures)
- [Conventions and parameters](#conventions-and-parameters)
- [Known limitations](#known-limitations)
- [References](#references)
- [Acknowledgments](#acknowledgments)

## Physics model

Dimensionless rotating frame with the primaries on the x-axis: mass 1 − μ at (−μ, 0)
and mass μ at (1 − μ, 0). The state is `[x, y, vx, vy]`, evolved by four coupled
first-order ODEs. The conserved quantity is the Jacobi constant

    C = x² + y² + 2(1 − μ)/r₁ + 2μ/r₂ − (vx² + vy²).

Lower C corresponds to higher energy in the sense C = −2(E − L_z) (inertial-frame
energy and angular momentum, in units where the rotation rate is 1).

Default system: Sun–Jupiter, μ = 9.5×10⁻⁴. Earth–Moon (μ = 0.01215) is used in the
Hill-approximation checks.

## Setup

Current environment: Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2
(pinned in `requirements.txt`). Some existing figures were made in an earlier
environment; see the next section.

```bash
python3.13 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Run all scripts from the repository root: they import each other as modules.

## Software versions and reproducibility

The figures so far were produced in two environments. The development environment
changed partway through the project (on 2026-12-09); the only differences are the
Python and NumPy versions.

| | Environment 1 (earlier) | Environment 2 (current) |
|---|---|---|
| Python | 3.12.3 | 3.13.18 |
| NumPy | 2.5.4 | 2.5.3 |
| SciPy | 1.18.1 | 1.18.1 |
| Matplotlib | 3.11.2 | 3.11.2 |

**Made in Environment 1:** `fig_trajectories.png`, `fig_divergence.png`,
`fig_libration.png`, `fig_dro.png`, `fig_error_scaling.png`, `fig_lyap_map.png`,
`fig_lyap_compare.png`, `fig_long_runs.png`, `fig_divergence_long.png`,
`fig_hill_check.png`, `fig_hill_scaling.png`, and the spot-check results from `spot_check.py`.

**Made in Environment 2:** `fig_horseshoe_long.png` (regenerated after relabeling run C),
`fig_bigtadpole_long.png`, `fig_lambda_vs_t.png`, `fig_bt_robustness.png`.
`fig_lyapunov_classification.png` and `lyapunov_classification.csv` combine data from
both environments.

### What a version change affects

Different library builds can round the last digit of some floating-point operations
differently. How much that matters depends on the orbit.

- **Regular orbits: not affected.** Rounding differences do not grow on regular orbits,
  so these results reproduce to plotting precision. Checked directly: run C in
  `horseshoe_long.py` gave identical λ and Jacobi drift in both environments, and the
  DRO λ values regenerated in Environment 2 match Environment 1 (λT = 11.9, 11.9, 9.2).
  This covers the tadpoles, the DROs, the Hill-approximation checks, and the tadpole
  curves in the error-scaling figure.
- **Chaotic orbits: affected in detail, not in conclusion.** A last-digit difference
  grows exponentially, so after a few hundred time units a chaotic trajectory is
  completely different, and its finite-time λ changes. Rerunning `horseshoe_long.py` in
  Environment 2 gave:

  | Run | λ(T = 20,000), Env 1 | λ(T = 20,000), Env 2 | Closest approach to planet, Env 1 → Env 2 |
  |---|---|---|---|
  | A (horseshoe) | 0.034 | 0.038 | 0.354 → 0.006 |
  | B (close encounters) | 0.054 | 0.023 | 0.004 → 0.003 |
  | C (large tadpole) | 0.0005 | 0.0005 | unchanged |
  | D (close encounters) | 0.0098 | 0.0105 | 0.009 → 0.023 |

  Run A stayed a horseshoe for the whole run in Environment 1 but escaped and passed
  close to the planet in Environment 2. Every chaotic orbit stayed chaotic.

  Results in this category: the horseshoe and scattering orbits in the trajectory,
  divergence, DRO-comparison and libration figures (beyond the first few hundred time
  units), the chaotic-orbit RK4 curve in the error-scaling figure, and individual
  chaotic points in the fixed-C λ maps and long reruns. Points near the classification
  thresholds may flip between "ambiguous" and "chaotic".

### Consequences

- Report chaotic-orbit results as ranges or ensemble statistics (for example,
  horseshoe/boundary orbits λ ≈ 0.02–0.04), not as single exact values.
- Exact chaotic trajectories will not match across machines or library versions.
- Regenerate all figures in one pinned environment before tagging the release (see below).

### Before tagging a release

- [ ] Write a single script that regenerates every figure from scratch and records the
      Python/NumPy/SciPy versions alongside each data file.
- [ ] Re-pin `requirements.txt` to the environment used for that final run.
- [ ] Rerun everything in that environment and update the version table above.

## Repository layout

**Core modules**

| File | Purpose |
|---|---|
| `cr3bp.py` | Equations of motion, Jacobi constant, fixed-step RK4, SciPy RK45 wrapper, ΔC(t), and the main Benettin Lyapunov estimator `lyapunov()`. |
| `explore2.py` | `ic(r, θ)`: initial conditions on a circular Kepler orbit about the barycenter, expressed in the rotating frame. Used by most scripts. Also contains an exploratory scan in its `__main__` block. |
| `lyap_map_lib.py` | Faster Benettin estimator `lam_traj()` (both trajectories integrated together) and `ic_axis()`, which starts a particle on the x-axis at a given Jacobi constant. |
| `divergence_run.py` | Also provides `rhs_multi()`, the equations of motion for several trajectories at once, used by the long-run scripts below. |

**Trajectories and error analysis**

| File | Purpose |
|---|---|
| `make_figures.py` | Trajectory figure and short (T = 1000) divergence/Lyapunov figure for the tadpole, horseshoe and scattering orbits. |
| `error_scaling_run.py` | RK4 vs. RK45 Jacobi-constant conservation for one orbit (`tadpole` or `chaotic`); writes `errscale_<orbit>.npz`. Uses a scalar-float copy of RK4 for speed; it agrees with `cr3bp.rk4` to about 1e-15 over a short test run. |
| `fig_error_scaling.py` | Error-scaling figure. Reads the two `errscale_*.npz` files. |

**Tadpole/horseshoe family: divergence and Lyapunov exponents**

| File | Purpose |
|---|---|
| `horseshoe_long.py` | Long runs (T = 20,000) of four starts near the tadpole/horseshoe boundary: A horseshoe, B and D close encounters, C large tadpole. Writes `hslong_<A–D>.npz`. |
| `libration_plot.py` | Azimuth-vs-time (libration) plot for the same four starts. |
| `divergence_run.py` | Δr(t) for one orbit (`tadpole`, `bigtadpole`, `horseshoe`, `chaotic`): a reference orbit plus 4 neighbors offset by 10⁻⁶ in position, to T = 10,000, with a tighter-tolerance convergence check. Writes `div_<orbit>.npz`. |
| `fig_divergence_long.py` | Four-panel Δr(t) figure with power-law fits (regular orbits) and exponential fits (chaotic orbits). |
| `lambda_run.py` | Benettin running λ(t) to T = 20,000 for `tadpole`, `bigtadpole` or `horseshoe`. Writes `lam_<orbit>.npz`. |
| `fig_lambda_vs_t.py` | λ(t) for the four orbits, plus the accumulated stretching λt for the large tadpole to T = 2×10⁵. |

**Large tadpole (r₀ = 1.045): long-time tests**

| File | Purpose |
|---|---|
| `bigtadpole_long.py` | Δr(t) to T = 200,000 in eight 25,000-unit segments. Takes the segment index; segment k reads the end state of segment k − 1. Writes `bt_seg<k>.npz`. |
| `fig_bigtadpole_long.py` | Libration-averaged Δr(t), power-law fit and local exponent. |
| `bigtadpole_benettin.py` | Benettin λ to T = 200,000 (renormalized every 10 units). Writes `bt_benettin.npz`. |
| `bt_benettin_variant.py` | Same, with a chosen tolerance and initial offset: `python bt_benettin_variant.py <rtol> <d0> <tag>`. Writes `bt_benettin_<tag>.npz`. |
| `fig_bt_robustness.py` | Compares the baseline run with the tolerance and offset variants. |
| `bt_diagnose.py` | Prints the Jacobi drift of the reference orbit and its libration range over the run (no figure). Needs `bt_seg*.npz`; writes `bt_libration.npy`. |

**Distant retrograde orbits (DROs)**

| File | Purpose |
|---|---|
| `dro.py` | Finds symmetric retrograde orbits about the planet (the DRO family) by shooting, at a target Jacobi constant. |
| `dro_run.py` | Long run (T = 20,000) for one DRO. Takes the Jacobi constant as its argument and writes `dro_<C>.npz`. |
| `chaotic_run.py` | Long run for the scattering orbit used as the same-C comparison. Writes `chaotic_1.07.npz`. |
| `fig_dro.py` | DRO comparison figure. Reads the `.npz` files above. |
| `dro_lambda.py` | Benettin λ(t) for the three DROs (used by the classification). Writes `dro_lam_<C>.npz`. |

**Fixed-C Lyapunov maps**

| File | Purpose |
|---|---|
| `lyap_map_run.py` | λ vs. starting distance from the planet at fixed C, for starts on the x-axis. Arguments: side of the planet (`+`/`-`), sign of vy (`+`/`-`), and optionally C (default 3.00262). Writes `lyapmap_<side>_<vy>.npz`, or `lyapmap_<C>_<side>_<vy>.npz` for other C. |
| `fig_lyap_map.py` | Map at C = 3.00262. |
| `fig_lyap_compare.py` | Maps at C = 3.00262 and C = 2.992 side by side. |
| `long_runs.py` | Reruns 28 starts that were ambiguous at T = 1500 out to T = 10,000. Takes a start and end index into its list, so it can run in batches. Writes `longruns_<i0>_<i1>.npy`. |
| `merge_longruns.py` | Combines the batch files into `longruns_all.npy`. |
| `fig_long_runs.py` | λ at T = 10,000 vs. λ at T = 1500 for those starts. |
| `spot_check.py` | Reruns 7 starts classified "regular" at T = 1500 out to T = 10,000 (prints results; writes `spot_check.npy`). |

**Classification**

| File | Purpose |
|---|---|
| `classify.py` | Computes the exponential-growth discriminant N and the separation rate for every saved run, classifies each as regular, ambiguous or chaotic, and writes `fig_lyapunov_classification.png` and `lyapunov_classification.csv`. |

**Hill approximation**

| File | Purpose |
|---|---|
| `hill_check.py` | Compares DROs in the full CR3BP with Hill's equations, using the same initial condition. |
| `hill_scaling.py` | Compares exactly periodic DROs in the full CR3BP and Hill's problem across μ. |

**Exploration (not needed for the figures)**

`dro_explore.py`, `explore.py`, `explore3.py`: early exploration scripts, kept for provenance.

## Reproducing the figures

Approximate run times are on a single laptop-class CPU. Commands that write data files
must run before the figure scripts that read them. Where several long commands are
chained, run them separately if your environment limits command time.

| Figure / output | Commands | Notes |
|---|---|---|
| `fig_trajectories.png`, `fig_divergence.png` | `python make_figures.py` | Under a minute. |
| `fig_error_scaling.png` | `python error_scaling_run.py tadpole`<br>`python error_scaling_run.py chaotic`<br>`python fig_error_scaling.py` | About a minute per run. |
| `fig_horseshoe_long.png` | `python horseshoe_long.py` | About 4 minutes. |
| `fig_libration.png` | `python libration_plot.py` | Seconds. |
| `fig_divergence_long.png` | `for c in tadpole bigtadpole horseshoe chaotic; do python divergence_run.py $c; done`<br>`python fig_divergence_long.py` | About 3 minutes in total. |
| `fig_dro.png` | `python dro_run.py 3.00262`, `python dro_run.py 2.9998`, `python dro_run.py 2.992`<br>`python chaotic_run.py`<br>`python fig_dro.py` | 1–2 minutes per run. |
| `fig_bigtadpole_long.png` | `for k in 0 1 2 3 4 5 6 7; do python bigtadpole_long.py $k; done`<br>`python fig_bigtadpole_long.py` | About 30 s per segment; segments must run in order. |
| `fig_bt_robustness.png` | `python bigtadpole_benettin.py`<br>`python bt_benettin_variant.py 1e-13 1e-6 tol13`<br>`python bt_benettin_variant.py 1e-12 1e-8 d0e-8`<br>`python bt_benettin_variant.py 1e-12 1e-5 d0e-5`<br>`python fig_bt_robustness.py` | About 4–5 minutes per run. |
| `fig_lambda_vs_t.png` | `for c in tadpole bigtadpole horseshoe; do python lambda_run.py $c; done`<br>`python fig_lambda_vs_t.py` | About 20 s per run. Also needs `chaotic_1.07.npz` (`chaotic_run.py`) and `bt_benettin.npz` (`bigtadpole_benettin.py`). |
| `fig_lyap_map.png` | `for a in + -; do for b in + -; do python lyap_map_run.py $a $b; done; done`<br>`python fig_lyap_map.py` | 2–4 minutes per scan (T = 1500, 46 starts each). |
| `fig_lyap_compare.png` | the four scans above, then `for a in + -; do for b in + -; do python lyap_map_run.py $a $b 2.992; done; done`<br>`python fig_lyap_compare.py` | Same cost as above, for the second value of C. |
| `fig_long_runs.png` | `python long_runs.py 0 28` (or in batches, e.g. `0 7`, `7 13`, ...)<br>`python merge_longruns.py`<br>`python fig_long_runs.py` | About 20 minutes in total. Needs all eight `lyapmap_*.npz` files. |
| Spot-check results | `python spot_check.py` | About 5 minutes. Prints results; writes `spot_check.npy`. |
| `fig_lyapunov_classification.png`, `lyapunov_classification.csv` | `python dro_lambda.py`<br>`python classify.py` | About 3 minutes for `dro_lambda.py`. Also needs the `lam_*.npz`, `chaotic_1.07.npz`, `bt_benettin.npz`, all eight `lyapmap_*.npz`, `longruns_all.npy` and `spot_check.npy` files from the rows above. |
| `fig_hill_check.png` | `python hill_check.py` | Under a minute. |
| `fig_hill_scaling.png` | `python hill_scaling.py` | A few minutes. The μ = 0.05 case does not converge (see below). |
| Large-tadpole diagnostics | `python bt_diagnose.py` | About 2 minutes. Needs `bt_seg*.npz`. |

## Conventions and parameters

- **μ default.** `cr3bp.py` defaults to `MU = 0.01215` (Earth–Moon), but the figure
  scripts pass `mu = 9.5e-4` (Sun–Jupiter) explicitly. Always pass `mu` when calling
  library functions.
- **Initial conditions.** `ic(r, θ)` places a particle at radius `r` and azimuth `θ`
  (degrees) about the barycenter with the circular Keplerian speed; the rotating-frame
  velocity is that speed minus the frame rotation. `ic_axis(x0, sign, C)` places a
  particle on the x-axis with vx = 0 and vy fixed by the Jacobi constant; the sign of vy
  chooses prograde or retrograde motion about the planet.
- **Time units.** Rotating-frame units in which the primaries' orbital angular rate is 1.
  For Sun–Jupiter, one unit ≈ 11.862 yr / 2π ≈ 1.89 yr.
- **Integrator tolerances.** Long trajectory runs use SciPy RK45 with rtol = 1e-11 and
  atol = 1e-13. The divergence runs and DRO shooting use DOP853 with rtol = 1e-12 and
  atol = 1e-14.
- **Lyapunov estimators.** All use the Benettin two-trajectory method with an initial
  offset in x, renormalizing the separation back to its initial size at fixed intervals.
  There are three implementations:

  | Implementation | Used by | Offset d₀ | Renormalization interval | Integration |
  |---|---|---|---|---|
  | `cr3bp.lyapunov()` | `make_figures.py`, `horseshoe_long.py`, `chaotic_run.py`, `dro_run.py`, `lambda_run.py`, `dro_lambda.py` | 10⁻⁶ | 1.0 | DOP853, rtol 1e-11, atol 1e-13, trajectories integrated separately |
  | `lyap_map_lib.lam_traj()` | `lyap_map_run.py`, `long_runs.py`, `spot_check.py` | 10⁻⁶ | 1.0 | DOP853, rtol 1e-10, atol 1e-12, trajectories integrated together |
  | `bigtadpole_benettin.py`, `bt_benettin_variant.py` | large-tadpole long-time tests | 10⁻⁶ (variants: 10⁻⁸, 10⁻⁵) | 10.0 | DOP853, rtol 1e-12 (variant: 1e-13), atol = rtol/100, integrated together |

  The reported λ is always a finite-time estimate; check that it converges with run
  length before interpreting it.
- **Divergence runs.** `divergence_run.py` and `bigtadpole_long.py` do not renormalize:
  a reference orbit and 4 neighbors offset by 10⁻⁶ in position (at 0°, 90°, 180°, 270°)
  are integrated together, and Δr is the position distance to each neighbor.
- **Regular vs. chaotic.** Two diagnostics are used.
  - Accumulated stretching λt: for a regular orbit nearby trajectories separate linearly,
    so λt ≈ ln t + const and λ falls as 1/t. For a chaotic orbit λt grows like λ∞ t.
  - Discriminant N = λ(T)·T − λ(T/2)·T/2, the e-folds of separation gained in the second
    half of a run: about ln 2 ≈ 0.7 for regular orbits, about λ∞·T/2 for chaotic ones.
    `classify.py` calls N < 3 regular and N > 10 chaotic; these thresholds are heuristic,
    chosen where the data cluster. The separation rate N/(T/2) estimates λ∞ without the
    early transient.
  - The dashed "regular level" line in the λ-map figures is 10/T, the value regular
    orbits reach at that T.

## Known limitations

- **Run C** in `horseshoe_long.py` (r = 1.045) is a large tadpole, not a horseshoe: its
  azimuth never reaches L3. The script's labels were corrected on 2026-12-09.
- **Chaotic runs depend on the environment.** Runs A, B and D in `horseshoe_long.py` are
  chaotic, but their exact λ values depend on the software environment (see the version
  table above). Runs A and D also depend on how long they are run.
- **Large tadpole beyond t ≈ 10⁵.** Its accumulated stretching follows ln t up to about
  t = 10⁵ and then rises faster (λt ≈ 22 at t = 2×10⁵, against ln t ≈ 12). A 10× tighter
  tolerance gives the same curve, so this is not integrator error. The extra stretching
  grows with the size of the initial offset: with d₀ = 10⁻⁸ the curve stays close to ln t.
  The likely interpretation, not proven, is that the orbit itself is regular or extremely
  weakly chaotic, while orbits 10⁻⁶–10⁻⁵ away lie in a thin chaotic layer near the
  tadpole/horseshoe boundary. Benettin estimates with a finite offset should be read as
  describing the neighborhood of an orbit.
- **Fixed-C maps are one slice of phase space.** They cover only starts on the x-axis
  (vx = 0), at two values of C, with T = 1500. The spot-checks show that most of the
  C = 3.00262 retrograde "island" is weakly chaotic at T = 10,000; only the start nearest
  the DRO looks regular.
- **Classification thresholds are heuristic.** The N < 3 and N > 10 cutoffs in
  `classify.py` were chosen from the data, not derived.
- **Hard-coded values.** `fig_divergence_long.py` draws reference Benettin slopes from
  numbers typed into the script (0.034 for the horseshoe, 0.083 for the scattering orbit,
  from Environment 1 runs). `classify.py` includes two rows (runs B and D of
  `horseshoe_long.py`) typed in from Environment 1 printed output. Both should read from
  saved data (`hslong_*.npz`, `lam_*.npz`) in the final rerun.
- **Direct exponential fits underestimate λ.** Fitting Δr(t) for the horseshoe and
  scattering orbits gives λ about 1.7× smaller than the Benettin values, because the
  growth is episodic (driven by individual close passes). Quote λ from Benettin averages.
- **Error scaling.** The observed RK4 convergence order of ΔC is 4.3–4.8 rather than
  exactly 4, measured on one regular and one chaotic orbit.
- **Hill approximation.** It differs from the full CR3BP in the Jacobi constant by
  roughly 4μ; this offset has not been derived. `hill_scaling.py` fails to converge at
  μ = 0.05; that case is excluded from the plot.
- **Coarse sampling.** Stored `.npz` trajectories from `dro_run.py` and `chaotic_run.py`
  are sampled every 0.5 time units, which is too coarse to plot DRO loops (period about
  1.8). `fig_dro.py` re-integrates for the trajectory panels.

## References

_Fill in after verifying each entry against the original. Candidates discussed so far:_

- V. Szebehely, _Theory of Orbits: The Restricted Problem of Three Bodies_ (Academic Press, 1967).
- M. Newman, _Computational Physics_, Ch. 8.
- S. H. Strogatz, _Nonlinear Dynamics and Chaos_.
- D. P. Hamilton and J. A. Burns, Icarus **92**, 118 (1991).
- M. Hénon, Astron. Astrophys. **1**, 223 (1969); Astron. Astrophys. **9**, 24 (1970).
- J. Wisdom, Astron. J. **85**, 1122 (1980).
- D. Bénest, Rev. Mex. Astron. Astrofis. **3** (1977).
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, Meccanica **15**, 9 (1980) (the Lyapunov-exponent method).
- P. Virtanen et al., Nature Methods **17**, 261 (2020) (SciPy).
- J. R. Dormand and P. J. Prince, J. Comput. Appl. Math. **6**, 19 (1980) (the RK45 scheme used by SciPy).

## Acknowledgments

_Replace with wording that meets the syllabus requirement._ Draft:
AI tools (Claude, by Anthropic) were used to help write and debug the simulation and
plotting code and to discuss background physics. All results were generated by running
the code in this repository.

## License

_Add a license, or state that the code is provided for coursework only._
