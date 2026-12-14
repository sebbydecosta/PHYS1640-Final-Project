"""Compare the chaos onset at two mass ratios (mu = 9.5e-4 and 3e-4).
All threshold_scan.py outputs for each mu are merged; where a start (r0, theta0) was run more
than once, the longest run is kept. Panel (a): N vs scaled Jacobi constant (C-3)/mu.
Panel (b): closest approach to the planet during the run, in Hill radii, vs (C-3)/mu."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cr3bp import jacobi
from explore2 import ic
NREG, NCH = 3.0, 10.0
SETS = {9.5e-4: ["coarse", "fine_in", "fine_out"],
        3e-4: ["mu3_coarse", "mu3_fine_in", "mu3_fine_out", "mu3_onset_in", "mu3_onset_out"]}
STY = {9.5e-4: ("C3", "o", "Sun–Jupiter"), 3e-4: ("C0", "s", "")}

def merged(mu):
    best = {}
    for tag in SETS[mu]:
        if not os.path.exists(f"scan_{tag}.npz"): continue
        for r in np.load(f"scan_{tag}.npz")["rows"]:
            k = (round(r[0], 6), r[1])
            if k not in best or r[2] > best[k][2]: best[k] = r
    R = np.array(sorted(best.values(), key=lambda r: (r[0], r[1])))
    rH = (mu/3)**(1/3)
    x = np.array([(jacobi(ic(r, np.radians(t)), mu) - 3)/mu for r, t in zip(R[:, 0], R[:, 1])])
    return dict(r0=R[:, 0], th=R[:, 1], T=R[:, 2], N=R[:, 5], x=x, dH=R[:, 8]/rH)

def onset(D, side):
    """Walk outward from the regular core; return (last all-regular r0, its min closest approach in r_H,
    its mean (C-3)/mu) and (first r0 with ensemble median N > NCH, its mean (C-3)/mu)."""
    m_side = D["r0"] < 1 if side == "in" else D["r0"] > 1
    ur = np.unique(D["r0"][m_side]); ur = ur[::-1] if side == "in" else ur
    last = first = None
    for u in ur:
        m = D["r0"] == u
        if first is None and (D["N"][m] < NREG).all(): last = (u, D["dH"][m].min(), D["x"][m].mean())
        if np.median(D["N"][m]) > NCH: first = (u, D["x"][m].mean()); break
    return last, first

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
print("chaos onset, walking outward from the regular tadpole core:")
for mu in SETS:
    D = merged(mu); c, mk, name = STY[mu]
    lab = rf"$\mu$ = {mu:g}" + (f" ({name})" if name else "")
    reg = D["N"] < NREG; ch = D["N"] > NCH; amb = ~reg & ~ch
    ax[0].scatter(D["x"], np.clip(D["N"], .1, None), s=8, c=c, marker=mk, alpha=.6, edgecolors="none", label=lab)
    ax[1].scatter(D["x"][reg], D["dH"][reg], s=9, c=c, marker=mk, alpha=.7, edgecolors="none", label=lab + ", regular")
    ax[1].scatter(D["x"][ch], np.clip(D["dH"][ch], .05, None), s=9, marker=mk, facecolors="none", edgecolors=c, lw=.6, alpha=.6, label=lab + ", chaotic")
    for side in ("in", "out"):
        last, first = onset(D, side)
        print(f"  mu={mu:g} {side:>3}: last all-regular r0={last[0]:.4f} (closest approach {last[1]:.2f} r_H, (C-3)/mu={last[2]:.2f});"
              f" first chaotic r0={first[0]:.4f} ((C-3)/mu={first[1]:.2f})" if last and first else f"  mu={mu:g} {side}: not bracketed")
a = ax[0]
a.set_yscale("log"); a.set_ylim(.1, 3e4); a.axvline(1, color="k", ls="--", lw=.8); a.text(1.02, 1e4, r"$C_{L3}$", fontsize=8)
a.axhspan(.1, NREG, color="C0", alpha=.06); a.axhspan(NCH, 3e4, color="C3", alpha=.06)
a.set_xlabel(r"scaled Jacobi constant $(C-3)/\mu$"); a.set_ylabel(r"$N$ (values < 0.1 shown at 0.1)")
a.set_title("(a) Onset does not line up in scaled energy", fontsize=9); a.legend(fontsize=7, loc="upper left"); a.grid(alpha=.25, which="both")
a = ax[1]
a.set_yscale("log"); a.set_ylim(.05, 30); a.axhspan(5, 6, color="gray", alpha=.2); a.text(a.get_xlim()[0] if False else -1.0, 6.3, "5–6 $r_H$", fontsize=8)
a.axvline(1, color="k", ls="--", lw=.8)
a.set_xlabel(r"scaled Jacobi constant $(C-3)/\mu$"); a.set_ylabel(r"closest approach to planet / $r_H$")
a.set_title("(b) Regular orbits end where approach reaches ~5–6 Hill radii", fontsize=9); a.legend(fontsize=6.5, loc="lower left"); a.grid(alpha=.25, which="both")
plt.tight_layout(); plt.savefig("fig_threshold_scaling.png", dpi=200)
