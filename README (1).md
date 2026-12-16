# Numerical Simulation and Chaos in the Planar Circular Restricted Three-Body Problem

Code and figures for the PHYS 1640 final project (Sebastian DeCosta, Professor Gouskos).
The project integrates the planar circular restricted three-body problem (CR3BP) and asks
how numerical error, orbit type, and chaos relate: error scaling of RK4 vs. adaptive RK45
(via conservation of the Jacobi constant), regular vs. chaotic trajectories, finite-time
Lyapunov exponents, and where chaos sets in along the tadpole–horseshoe family.

> **Paper:** _link or citation to the final paper goes here_
> **Code release:** _link to the tagged GitHub release goes here_

## Contents

- [Quick start](#quick-start)
- [Figures in the paper](#figures-in-the-paper)
- [Physics model](#physics-model)
- [Software versions and reproducibility](#software-versions-and-reproducibility)
- [Repository layout](#repository-layout)
- [Reproducing the figures](#reproducing-the-figures)
- [Conventions and parameters](#conventions-and-parameters)
- [Known limitations](#known-limitations)
- [References](#references)
- [Acknowledgments](#acknowledgments)

## Quick start

```bash
python3.14 -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements.txt
sha256sum -c SHA256SUMS              # optional: confirm the scripts match the release
python run_all.py                    # regenerate every data file and figure (~6 h)
```

Run everything from the repository root: the scripts import each other as modules.
`python run_all.py --list` shows the steps and their run times, and `--help` lists the
options for running part of the pipeline (see [Reproducing the figures](#reproducing-the-figures)).

## Figures in the paper

| Paper figure | File | Made by |
|---|---|---|
| Fig. 1: integrator accuracy (RK4 vs. RK45) | `fig_error_scaling.png` | `error_scaling_run.py`, `fig_error_scaling.py` |
| Fig. 2: regular vs. chaotic orbits | `fig_regular_chaotic.pdf` (and `.png`) | `fig_regular_chaotic.py` |
| Fig. 3: the chaos threshold at two mass ratios | `fig_chaos_threshold.pdf` (and `.png`) | `fig_chaos_threshold.py` |
| Fig. S1: Hill approximation | `fig_hill_scaling.png` | `hill_scaling.py` |
| Fig. S2: fixed-C Lyapunov maps | `fig_lyap_compare.png` | `lyap_map_run.py`, `fig_lyap_compare.py` |
| Fig. S3: large-tadpole robustness | `fig_bt_robustness.png` | `bigtadpole_benettin.py`, `bt_benettin_variant.py`, `fig_bt_robustness.py` |

The other figures in the repository are intermediate or diagnostic figures from the
development of the project.

## Physics model

Dimensionless rotating frame with the primaries on the x-axis: mass 1 − μ at (−μ, 0)
and mass μ at (1 − μ, 0). The state is `[x, y, vx, vy]`, evolved by four coupled
first-order ODEs. The conserved quantity is the Jacobi constant

    C = x² + y² + 2(1 − μ)/r₁ + 2μ/r₂ − (vx² + vy²).

Lower C corresponds to higher energy in the sense C = −2(E − L_z) (inertial-frame
energy and angular momentum, in units where the rotation rate is 1).

Default system: Sun–Jupiter, μ = 9.5×10⁻⁴. The chaos-threshold comparison also uses
μ = 3×10⁻⁴, and the Hill-approximation checks scan μ from 10⁻⁶ to Earth–Moon (0.01215).

## Software versions and reproducibility

**All figures and data files in this release come from one run of `run_all.py`:**

| | |
|---|---|
| Date | 2026-12-15 |
| Code | git commit `9ca1f1f` (no uncommitted changes) |
| Machine | GitHub Codespace, Linux x86_64 |
| Python | 3.14.2 |
| NumPy | 2.5.3 |
| SciPy | 1.18.1 |
| Matplotlib | 3.11.2 |
| Run time | about 6 hours (single core; steps run one after another) |

Provenance is recorded automatically. `run_manifest.json` lists every step with its
commands, timing and outputs, and each data file has a `<file>.meta.json` next to it
with the versions, platform, git commit and command that produced it. The two paper
figures `fig_regular_chaotic` and `fig_chaos_threshold` were added afterwards as
figure-only steps (they only read the saved data and re-plot it), run with
`python run_all.py --only paper_fig_regular_chaotic,paper_fig_chaos_threshold` in the
same environment; `run_manifest.json` records that run separately.

### What a change of software version affects

During development the code ran in two earlier environments (Python 3.12.3 with
NumPy 2.5.4, then Python 3.13.18 with NumPy 2.5.3). Comparing them shows what to expect
if you rerun the code elsewhere. Different builds can round the last digit of some
floating-point operations differently, and how much that matters depends on the orbit.

- **Regular orbits: not affected.** Rounding differences do not grow on regular orbits,
  so these results reproduce to plotting precision. The large tadpole (run C of
  `horseshoe_long.py`) gave identical λ and Jacobi drift in both development
  environments, and the DRO λ values matched (λT = 11.9, 11.9, 9.2). This covers the
  tadpoles, the DROs, the Hill-approximation checks and the tadpole curves in the
  error-scaling figure.
- **Chaotic orbits: affected in detail, not in conclusion.** A last-digit difference
  grows exponentially, so after a few hundred time units a chaotic trajectory is
  completely different and its finite-time λ changes. For the chaotic runs of
  `horseshoe_long.py` (T = 20,000), the two development environments gave:

  | Run | λ, development env. 1 | λ, development env. 2 | Closest approach to planet, env. 1 → 2 |
  |---|---|---|---|
  | A (horseshoe) | 0.034 | 0.038 | 0.354 → 0.006 |
  | B (close encounters) | 0.054 | 0.023 | 0.004 → 0.003 |
  | D (close encounters) | 0.0098 | 0.0105 | 0.009 → 0.023 |

  Run A stayed a horseshoe for the whole run in one environment but escaped and passed
  close to the planet in the other. Every chaotic orbit stayed chaotic.

  The final run (Python 3.14.2, NumPy 2.5.3) reproduced development environment 2
  (Python 3.13.18, NumPy 2.5.3) exactly for runs A, B and D, so the NumPy build, not the
  Python version, is what changed these results. Results first computed in environment 1
  changed in the final run where the orbit is chaotic: for example the scattering orbit
  (r₀ = 1.07) has λ(T = 20,000) = 0.065 in the final run versus 0.075 in environment 1,
  while its second-half separation rate (0.067) is unchanged.

Consequences:

- Chaotic-orbit results are reported as ranges or ensemble statistics, not exact values.
- Exact chaotic trajectories will not match across machines or library versions.
  Classifications (regular vs. chaotic) and ensemble-based results such as the chaos
  threshold are robust; individual points near the classification cutoffs may flip.

### Release checklist

- [x] Single script that regenerates every figure and records versions (`run_all.py`)
- [x] Full rerun in one environment (2026-12-15, see table above)
- [x] `requirements.txt` pinned to that environment
- [ ] Run the two paper-figure steps:
      `python run_all.py --only paper_fig_regular_chaotic,paper_fig_chaos_threshold`
- [ ] Check the scripts against the checksums: `sha256sum -c SHA256SUMS`
- [ ] Commit the final data files, figures, `run_manifest.json` and `*.meta.json`
- [ ] Tag the release (`git tag -a v1.0`), publish it on GitHub, and fill in the links
      at the top of this file

## Repository layout

**Pipeline and support files**

| File | Purpose |
|---|---|
| `run_all.py` | Runs every step in dependency order, archives old data first, checks inputs, logs output, and records provenance. See [Reproducing the figures](#reproducing-the-figures). |
| `requirements.txt` | Pinned package versions (and the Python version, as a comment). |
| `SHA256SUMS` | Checksums of every script and `requirements.txt`; `sha256sum -c SHA256SUMS` confirms a copy matches the release. |
| `run_manifest.json` | Record of each `run_all.py` run: environment, steps, timing, outputs. |
| `.gitignore` | Keeps `run_all.py`'s working folders (`previous_runs/`, `logs/`) and resume state out of git. |

**Core modules**

| File | Purpose |
|---|---|
| `cr3bp.py` | Equations of motion, Jacobi constant, fixed-step RK4, SciPy RK45 wrapper, ΔC(t), and the main Benettin Lyapunov estimator `lyapunov()`. |
| `explore2.py` | `ic(r, θ)`: initial conditions on a circular Kepler orbit about the barycenter, expressed in the rotating frame. Used by most scripts. Also contains an exploratory scan in its `__main__` block. |
| `lyap_map_lib.py` | Faster Benettin estimator `lam_traj()` (both trajectories integrated together), `rhs2()`, and `ic_axis()`, which starts a particle on the x-axis at a given Jacobi constant. |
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
| `fig_divergence_long.py` | Four-panel Δr(t) figure with power-law fits (regular orbits) and exponential fits (chaotic orbits); the reference Benettin slopes are read from `lam_horseshoe.npz` and `chaotic_1.07.npz`. |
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

**Chaos threshold along the tadpole–horseshoe family**

| File | Purpose |
|---|---|
| `threshold_scan.py` | For starts on a circular orbit of radius r₀ at θ₀ = 59°, 60°, 61°: Benettin λ, the discriminant N, and orbit-type diagnostics (whether the orbit reaches L3, closest approach to the planet). `python threshold_scan.py <tag> <r_start> <r_stop> <r_step> [T] [mu]`; writes `scan_<tag>.npz` and resumes from a partial file if one exists. |
| `fig_threshold.py` | Sun–Jupiter threshold figure: coarse overview (T = 3000) and zooms of both transitions (T = 10,000). |
| `fig_threshold_scaling.py` | Compares μ = 9.5×10⁻⁴ and μ = 3×10⁻⁴: N and closest approach (in Hill radii) against the scaled Jacobi constant (C − 3)/μ. |

**Paper figures** (re-plot saved data; no new simulations)

| File | Purpose |
|---|---|
| `fig_regular_chaotic.py` | Fig. 2: orbit gallery (tadpole, horseshoe, scattering orbit, DRO), separation Δr(t), Benettin λ(t), and the fixed-C map at C = 3.00262. Re-integrates the four short orbits for the top row (a few seconds); every other panel reads saved data (`div_*.npz`, `lam_*.npz`, `chaotic_1.07.npz`, `dro_lam_3.00262.npz`, `lyapmap_+_*.npz`). Writes `fig_regular_chaotic.png` and `.pdf`. |
| `fig_chaos_threshold.py` | Fig. 3: discriminant N against starting radius for both mass ratios, N against the scaled Jacobi constant, and closest approach in Hill radii. Reads all `scan_*.npz`. Writes `fig_chaos_threshold.png` and `.pdf`. |

**Hill approximation**

| File | Purpose |
|---|---|
| `hill_check.py` | Compares DROs in the full CR3BP with Hill's equations, using the same initial condition. |
| `hill_scaling.py` | Compares exactly periodic DROs in the full CR3BP and Hill's problem across μ. |

**Exploration (not needed for the figures)**

`dro_explore.py`, `explore.py`, `explore3.py`: early exploration scripts, kept for provenance.

## Reproducing the figures

`python run_all.py` regenerates everything. For each step it first moves that step's
existing data files into `previous_runs/<timestamp>/` (some scripts resume from or merge
existing files, so a fresh run must not see stale ones), checks that the inputs from
earlier steps exist, runs the commands (output in `logs/<step>.log`), and stops at the
first failure. It prints a progress line every 5 minutes during long commands, which
also keeps cloud environments such as GitHub Codespaces from shutting down for
inactivity.

Options:

| Command | Effect |
|---|---|
| `python run_all.py --list` | List the steps, their run times and outputs. |
| `python run_all.py --dry-run` | Show what would be archived and run, without running. |
| `python run_all.py --only a,b` | Run only these steps. |
| `python run_all.py --skip a,b` | Run everything except these steps. |
| `python run_all.py --from step` | Start at this step and run the rest. |
| `python run_all.py --resume` | Continue an interrupted run: skip completed steps and keep partial data files. |

Steps, in order, with the time each took in the final run:

| Step | Produces | Time |
|---|---|---|
| `trajectories` | `fig_trajectories.png`, `fig_divergence.png` | 1 min |
| `error_scaling` | `errscale_*.npz`, `fig_error_scaling.png` | < 1 min |
| `horseshoe_long` | `hslong_*.npz`, `fig_horseshoe_long.png` | 8 min |
| `libration` | `fig_libration.png` | < 1 min |
| `lambda_runs` | `lam_*.npz` | 2 min |
| `chaotic_run` | `chaotic_1.07.npz` | 3 min |
| `divergence` | `div_*.npz`, `fig_divergence_long.png` | 6 min |
| `dro` | `dro_<C>.npz`, `fig_dro.png` | 19 min |
| `dro_lambda` | `dro_lam_*.npz` | 7 min |
| `hill` | `fig_hill_check.png`, `fig_hill_scaling.png` | 1 min |
| `bigtadpole_long` | `bt_seg*.npz`, `fig_bigtadpole_long.png` | 10 min |
| `bigtadpole_benettin` | `bt_benettin.npz` | 9 min |
| `bt_variants` | `bt_benettin_*.npz`, `fig_bt_robustness.png` | 29 min |
| `bt_diagnose` | `bt_libration.npy` (printed diagnostics) | 4 min |
| `lambda_vs_t` | `fig_lambda_vs_t.png` | < 1 min |
| `lyap_maps` | `lyapmap_*.npz`, `fig_lyap_map.png`, `fig_lyap_compare.png` | 33 min |
| `long_runs` | `longruns_*.npy`, `fig_long_runs.png` | 26 min |
| `spot_check` | `spot_check.npy` (printed results) | 4 min |
| `classify` | `lyapunov_classification.csv`, `fig_lyapunov_classification.png` | < 1 min |
| `threshold_mu1` | `scan_coarse.npz`, `scan_fine_*.npz`, `fig_threshold.png` | 79 min |
| `threshold_mu3` | `scan_mu3_*.npz`, `fig_threshold_scaling.png` | 117 min |
| `paper_fig_regular_chaotic` | `fig_regular_chaotic.png`, `.pdf` (paper Fig. 2) | < 1 min |
| `paper_fig_chaos_threshold` | `fig_chaos_threshold.png`, `.pdf` (paper Fig. 3) | < 1 min |

`python run_all.py --dry-run` prints the exact command lines for every step, so any step
can also be run by hand. A figure whose appearance you change only needs its figure
script rerun (for example `python fig_threshold.py`); figure scripts read saved data and
do not rerun the simulations.

## Conventions and parameters

- **μ default.** `cr3bp.py` defaults to `MU = 0.01215` (Earth–Moon), but the figure
  scripts pass `mu` explicitly (9.5×10⁻⁴ unless stated). Always pass `mu` when calling
  library functions.
- **Initial conditions.** `ic(r, θ)` places a particle at radius `r` and azimuth `θ`
  (degrees) about the barycenter with the circular Keplerian speed; the rotating-frame
  velocity is that speed minus the frame rotation. It does not depend on μ.
  `ic_axis(x0, sign, C)` places a particle on the x-axis with vx = 0 and vy fixed by the
  Jacobi constant; the sign of vy chooses prograde or retrograde motion about the planet.
- **Time units.** Rotating-frame units in which the primaries' orbital angular rate is 1.
  For Sun–Jupiter, one unit ≈ 11.862 yr / 2π ≈ 1.89 yr.
- **Hill radius.** r_H = (μ/3)^(1/3): 0.068 for μ = 9.5×10⁻⁴, 0.046 for μ = 3×10⁻⁴.
- **Integrator tolerances.** Long trajectory runs use SciPy RK45 with rtol = 1e-11 and
  atol = 1e-13. The divergence runs and DRO shooting use DOP853 with rtol = 1e-12 and
  atol = 1e-14.
- **Lyapunov estimators.** All use the Benettin two-trajectory method with an initial
  offset in x, renormalizing the separation back to its initial size at fixed intervals:

  | Implementation | Used by | Offset d₀ | Renormalization interval | Integration |
  |---|---|---|---|---|
  | `cr3bp.lyapunov()` | `make_figures.py`, `horseshoe_long.py`, `chaotic_run.py`, `dro_run.py`, `lambda_run.py`, `dro_lambda.py` | 10⁻⁶ | 1.0 | DOP853, rtol 1e-11, atol 1e-13, trajectories integrated separately |
  | `lyap_map_lib.lam_traj()` | `lyap_map_run.py`, `long_runs.py`, `spot_check.py` | 10⁻⁶ | 1.0 | DOP853, rtol 1e-10, atol 1e-12, trajectories integrated together |
  | `threshold_scan.py` (own loop, same settings as `lam_traj`) | threshold scans | 10⁻⁶ | 1.0 | DOP853, rtol 1e-10, atol 1e-12, integrated together |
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
    `classify.py`, `fig_threshold.py`, `fig_threshold_scaling.py` and
    `fig_chaos_threshold.py` call N < 3 regular
    and N > 10 chaotic; these thresholds are heuristic, chosen where the data cluster.
    The separation rate N/(T/2) estimates λ∞ without the early transient.
  - The dashed "regular level" line in the λ-map figures is 10/T, the value regular
    orbits reach at that T.
- **Orbit types in the threshold scans.** "Close encounter": came within one Hill radius
  of the planet during the run. "Horseshoe": reached an azimuth of at least 175° (the L3
  side) without a close encounter. "Tadpole": neither.

## Known limitations

- **Chaotic results depend on the environment.** Exact λ values and trajectories of
  chaotic orbits differ across software versions (see above). The released figures come
  from one environment; reruns elsewhere will match in classification, not in detail.
- **Large tadpole beyond t ≈ 10⁵.** Its accumulated stretching λt follows ln t up to
  about t = 10⁵ (12.5 against ln t = 11.5) and then rises faster, reaching 21.6 at
  t = 2×10⁵ (ln t = 12.2). A 10× tighter tolerance gives the same curve, so this is not
  integrator error, and Jacobi drift stays at 10⁻¹³. The extra stretching grows with the
  size of the initial offset: λt at t = 2×10⁵ is 10.8 for d₀ = 10⁻⁸, 21.6 for 10⁻⁶ and
  25.4 for 10⁻⁵. The likely interpretation, not proven, is that the orbit itself is
  regular, while orbits 10⁻⁶–10⁻⁵ away lie in a thin chaotic layer near the
  tadpole/horseshoe boundary. Benettin estimates with a finite offset should be read as
  describing the neighborhood of an orbit. (The d₀ = 10⁻⁸ run sits close to the
  integration noise, and its exact values differed between development and final runs;
  the conclusion that it stays near ln t did not.)
- **Fixed-C maps are one slice of phase space.** They cover only starts on the x-axis
  (vx = 0), at two values of C, with T = 1500. The spot-checks show that most of the
  C = 3.00262 retrograde "island" is weakly chaotic at T = 10,000; only the start nearest
  the DRO looks regular.
- **Chaos threshold: scope.** The threshold scans follow one family of starting
  conditions (circular orbits near θ₀ = 60°) at two mass ratios, with finite run lengths
  (T = 3000–18,000), so extremely weak chaos (λ ≲ 10⁻⁴) cannot be detected. Two mass
  ratios are not enough to fix how the critical closest approach scales with μ. The
  closest-approach criterion applies to the co-orbital family only: retrograde DROs stay
  regular inside one Hill radius.
- **Classification thresholds are heuristic.** The N < 3 and N > 10 cutoffs were chosen
  from the data, not derived.
- **Direct exponential fits underestimate λ.** Fitting Δr(t) for the horseshoe and
  scattering orbits gives λ = 0.018 and 0.049, against Benettin values at t = 10⁴ of
  0.027 and 0.063, about 1.3–1.5× lower, because the growth is episodic (driven by
  individual close passes). Quote λ from Benettin averages.
- **Misleading tolerance printout.** `divergence_run.py` prints a tolerance check that,
  for chaotic orbits, also compares times after the trajectories have already separated,
  so it shows large values (6.3×10² and 8.7×10² for the horseshoe and scattering orbits).
  The meaningful check, printed by `fig_divergence_long.py`, compares only times before
  the separation first reaches 10⁻² and gives 1.8×10⁻⁹ and 3.4×10⁻⁹.
- **Error scaling.** The observed RK4 convergence order of ΔC is 4.3–4.8 rather than
  exactly 4 (4.76, 4.71, 4.50, 4.33 for successive halvings, tending toward 4), measured
  on one regular and one chaotic orbit.
- **Hill approximation.** It differs from the full CR3BP in the Jacobi constant by
  roughly 4μ; this offset has not been derived. `hill_scaling.py` fails to converge at
  μ = 0.05; that case is excluded from the plot.
- **Coarse sampling.** Stored `.npz` trajectories from `dro_run.py` and `chaotic_run.py`
  are sampled every 0.5 time units, which is too coarse to plot DRO loops (period about
  1.8). `fig_dro.py` re-integrates for the trajectory panels.

## References

_Fill in after verifying each entry against the original. Candidates discussed so far:_

- V. Szebehely, _Theory of Orbits: The Restricted Problem of Three Bodies_ (Academic Press, 1967).
- C. D. Murray and S. F. Dermott, _Solar System Dynamics_ (Cambridge University Press, 1999), Ch. 3 (Jacobi constant, Lagrange points, tadpole and horseshoe orbits).
- M. Newman, _Computational Physics_, Ch. 8.
- S. H. Strogatz, _Nonlinear Dynamics and Chaos_.
- D. P. Hamilton and J. A. Burns, Icarus **92**, 118 (1991).
- M. Hénon, Astron. Astrophys. **1**, 223 (1969); Astron. Astrophys. **9**, 24 (1970).
- J. Wisdom, Astron. J. **85**, 1122 (1980).
- D. Bénest, Rev. Mex. Astron. Astrofis. **3** (1977).
- L. Liberato and O. C. Winter, "The structure of the co-orbital stable regions as a function of the mass ratio," arXiv:2007.13814 (2020) (horseshoe orbits survive only for μ ≲ 9.5×10⁻⁴).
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
