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

Tested with Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, Matplotlib 3.11.2.

```bash
python -m venv .venv
source .venv/bin/activate
pip install numpy==2.5.4 scipy==1.18.1 matplotlib==3.11.2
```

Run all scripts from the repository root: they import each other as modules.

## Repository layout

| File | Purpose |
|---|---|
| `cr3bp.py` | Core library: equations of motion, Jacobi constant, fixed-step RK4, SciPy RK45 wrapper, ΔC(t), Benettin Lyapunov estimator. |
| `explore2.py` | `ic(r, θ)`: initial conditions on a circular Kepler orbit about the barycenter, expressed in the rotating frame. Used by most scripts. Also contains an exploratory scan (see the `__main__` block). |
| `make_figures.py` | Trajectory figure and divergence/Lyapunov figure for the tadpole, horseshoe, and chaotic orbits. |
| `horseshoe_long.py` | Long runs (T = 20,000) of four starting points near the tadpole/horseshoe boundary. |
| `libration_plot.py` | Azimuth-vs-time (libration) plot for the same four starting points. |
| `dro.py` | Finds symmetric retrograde orbits about the planet (the DRO family) by shooting, at a target Jacobi constant. |
| `dro_run.py` | Long run (T = 20,000) for one DRO. Takes the Jacobi constant as its argument and writes `dro_<C>.npz`. |
| `chaotic_run.py` | Long run for the chaotic orbit used as the same-C comparison. Writes `chaotic_1.07.npz`. |
| `fig_dro.py` | DRO comparison figure. Reads the `.npz` files above. |
| `hill_check.py` | Compares DROs in the full CR3BP with Hill's equations, using the same initial condition. |
| `hill_scaling.py` | Compares exactly periodic DROs in the full CR3BP and Hill's problem across μ. |
| `dro_explore.py`, `explore.py`, `explore3.py` | Early exploration scripts, kept for provenance. Not needed to reproduce the figures. |

## Reproducing the figures

Approximate run times are on a single laptop-class CPU.

| Figure file | Command | Notes |
|---|---|---|
| `fig_trajectories.png`, `fig_divergence.png` | `python make_figures.py` | Under a minute. Prints λ at T = 1000. |
| `fig_horseshoe_long.png` | `python horseshoe_long.py` | About 4 minutes. Prints λ at several times and the Jacobi drift for each run. |
| `fig_libration.png` | `python libration_plot.py` | Seconds. |
| `fig_dro.png` | `python dro_run.py 3.00262 && python dro_run.py 2.9998 && python dro_run.py 2.992 && python chaotic_run.py && python fig_dro.py` | The long runs take 1–2 minutes each. Run them as separate commands if your environment limits command time. |
| `fig_hill_check.png` | `python hill_check.py` | Under a minute. |
| `fig_hill_scaling.png` | `python hill_scaling.py` | A few minutes. The μ = 0.05 case does not converge (see below). |

The RK4 vs. RK45 error-scaling figure (max ΔC against Δt) is not yet in the repo.

## Conventions and parameters

- **μ default.** `cr3bp.py` defaults to `MU = 0.01215` (Earth–Moon), but the figure
  scripts pass `mu = 9.5e-4` (Sun–Jupiter) explicitly. Always pass `mu` when calling
  library functions.
- **Initial conditions.** `ic(r, θ)` places a particle at radius `r` and azimuth `θ`
  (degrees) about the barycenter with the circular Keplerian speed; the rotating-frame
  velocity is that speed minus the frame rotation.
- **Lyapunov estimate.** Benettin two-trajectory method: initial offset 10⁻⁶ in x,
  separation renormalized every 1.0 time unit, DOP853 integration with
  rtol = 1e-11 and atol = 1e-13. The reported λ is a finite-time estimate; check that
  it converges with run length before interpreting it.
- **Integrator tolerances.** Long trajectory runs use SciPy RK45 with rtol = 1e-11 and
  atol = 1e-13 (1e-12 / 1e-14 in the divergence and DRO-shooting code).
- **Time units.** Rotating-frame units in which the primaries' orbital angular rate is 1.

## Known limitations

- In `horseshoe_long.py`, run C (r = 1.045) is labeled a horseshoe in the script, but
  its azimuth never reaches L3, so it is a large tadpole.
- Runs A (r = 1.050) and D (θ = 65°) are ambiguous: A's λ plateaus near 0.034 and D's
  is still drifting at T = 20,000. Longer runs or averages over nearby initial
  conditions are needed before classifying them.
- Chaos classification for individual orbits rests on a single initial condition each.
  A scan of λ over many initial conditions at fixed C has not been done yet.
- Hill's approximation differs from the full CR3BP in the Jacobi constant by roughly
  4μ; this offset has not been derived.
- `hill_scaling.py` fails to converge at μ = 0.05; that case is excluded from the plot.
- Stored `.npz` trajectories are sampled every 0.5 time units, which is too coarse to
  plot DRO loops (period about 1.8). `fig_dro.py` re-integrates for the trajectory panels.

## References

_Fill in after verifying each entry against the original. Candidates discussed so far:_

- V. Szebehely, _Theory of Orbits: The Restricted Problem of Three Bodies_ (Academic Press, 1967).
- M. Newman, _Computational Physics_, Ch. 8.
- S. H. Strogatz, _Nonlinear Dynamics and Chaos_.
- D. P. Hamilton and J. A. Burns, Icarus **92**, 118 (1991).
- M. Hénon, Astron. Astrophys. **1**, 223 (1969); Astron. Astrophys. **9**, 24 (1970).
- J. Wisdom, Astron. J. **85**, 1122 (1980).
- D. Bénest, Rev. Mex. Astron. Astrofis. **3** (1977).
- P. Virtanen et al., Nature Methods **17**, 261 (2020) (SciPy).
- J. R. Dormand and P. J. Prince, J. Comput. Appl. Math. **6**, 19 (1980) (the RK45 scheme used by SciPy).

## Acknowledgments

_Replace with wording that meets the syllabus requirement._ Draft:
AI tools (Claude, by Anthropic) were used to help write and debug the simulation and
plotting code and to discuss background physics. All results were generated by running
the code in this repository.

## License

_Add a license, or state that the code is provided for coursework only._
