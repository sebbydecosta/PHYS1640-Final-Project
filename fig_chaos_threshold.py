"""Fig. 3 of the paper: the chaos threshold along the tadpole-horseshoe family at two mass ratios.

(a), (b): discriminant N against starting radius r0 for mu = 9.5e-4 (Sun-Jupiter) and mu = 3e-4,
          colored by orbit type, with the regular core shaded and the tadpole-horseshoe boundary marked.
(c):      N against the scaled Jacobi constant (C - 3)/mu for both mass ratios: the onsets do not line up.
(d):      closest approach to the planet (in Hill radii) against (C - 3)/mu: regular orbits end at the
          same distance, about 5.5-6 r_H, for both mass ratios.

Reads the threshold_scan.py outputs scan_*.npz (all of them, merged per mass ratio; where a start was
run more than once the longest run is kept). Only reads saved data.
Writes fig_chaos_threshold.png (300 dpi) and fig_chaos_threshold.pdf (vector, for LaTeX).
"""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from cr3bp import jacobi
from explore2 import ic

NREG, NCH = 3.0, 10.0
SETS = {9.5e-4: ["coarse", "fine_in", "fine_out"],
        3e-4: ["mu3_coarse", "mu3_fine_in", "mu3_fine_out", "mu3_onset_in", "mu3_onset_out"]}
# orbit-type colors match Fig. 2 (tadpole = slot 1, horseshoe = slot 2, scattering / close encounter = slot 3)
TYPE_COL = {"tadpole": "#257de0", "horseshoe": "#f47230", "close encounter": "#00b894"}
INK, INK2, GRID, CORE = "#1a1a1a", "#666666", "#e5e5e5", "#f0f0f0"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "font.family": "serif", "mathtext.fontset": "cm"})

def grid(a): a.grid(color=GRID, lw=.5, which="major"); a.set_axisbelow(True)
def label(a, s): a.text(0.025, 0.965, s, transform=a.transAxes, ha="left", va="top", fontsize=9, fontweight="bold",
                        color=INK, bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"), zorder=10)

def merged(mu):
    best = {}
    for tag in SETS[mu]:
        f = f"scan_{tag}.npz"
        if not os.path.exists(f): raise SystemExit(f"missing {f} (made by threshold_scan.py; run_all.py steps threshold_mu1/threshold_mu3)")
        for r in np.load(f)["rows"]:
            k = (round(r[0], 6), r[1])
            if k not in best or r[2] > best[k][2]: best[k] = r
    R = np.array(sorted(best.values(), key=lambda r: (r[0], r[1])))
    rH = (mu/3)**(1/3)
    D = dict(r0=R[:, 0], th=R[:, 1], T=R[:, 2], N=R[:, 5], azmax=R[:, 6], dH=R[:, 8]/rH)
    D["x"] = np.array([(jacobi(ic(r, np.radians(t)), mu) - 3)/mu for r, t in zip(D["r0"], D["th"])])
    D["typ"] = np.where(R[:, 8] < rH, "close encounter", np.where(R[:, 6] >= 175, "horseshoe", "tadpole"))
    return D

def regular_core(D):
    """Last r0 on each side (walking outward from r0 = 1) whose whole ensemble is regular, before the
    first r0 whose ensemble median is chaotic."""
    out = []
    for side in ("in", "out"):
        ur = np.unique(D["r0"][(D["r0"] < 1) if side == "in" else (D["r0"] > 1)])
        ur = ur[::-1] if side == "in" else ur
        last = None
        for u in ur:
            m = D["r0"] == u
            if np.median(D["N"][m]) > NCH: break
            if (D["N"][m] < NREG).all(): last = u
        out.append(last)
    return out

def L3_boundary(mu):
    """Starting radii (at theta0 = 60 deg) whose Jacobi constant equals C_L3: the tadpole-horseshoe boundary."""
    dOm = lambda x: x - (1-mu)*(x+mu)/abs(x+mu)**3 - mu*(x-1+mu)/abs(x-1+mu)**3
    CL3 = jacobi([brentq(dOm, -1.1, -0.9), 0, 0, 0], mu)
    f = lambda r: jacobi(ic(r, np.radians(60)), mu) - CL3
    return brentq(f, 0.85, 0.9999), brentq(f, 1.0001, 1.15)

data = {mu: merged(mu) for mu in SETS}
fig = plt.figure(figsize=(7.0, 5.0))
gs = fig.add_gridspec(2, 2, hspace=.42, wspace=.22)

# ---- (a), (b): N against r0
for j, (mu, name) in enumerate([(9.5e-4, r"$\mu=9.5\times10^{-4}$ (Sun–Jupiter)"), (3e-4, r"$\mu=3\times10^{-4}$")]):
    a = fig.add_subplot(gs[0, j]); D = data[mu]
    lo, hi = regular_core(D)
    a.axvspan(lo, hi, color=CORE, zorder=0, label="regular core (all starts $N<3$)")
    a.set_yscale("log")
    for k, c in TYPE_COL.items():
        m = D["typ"] == k
        a.scatter(D["r0"][m], np.clip(D["N"][m], .1, None), s=7, color=c, edgecolors="none", zorder=3, label=k)
    for y in (NREG, NCH): a.axhline(y, color=INK2, ls="--", lw=.6, zorder=1)
    for i, rb in enumerate(L3_boundary(mu)):
        a.axvline(rb, color=INK, ls=":", lw=.9, zorder=1, label=(r"$C=C_{L_3}$ (tadpole–horseshoe boundary)" if i == 0 else None))
    a.set_xlim(0.935, 1.065); a.set_ylim(.1, 3e3)
    a.set_xlabel(r"starting radius $r_0$ ($\theta_0\approx60^\circ$)")
    if j == 0: a.set_ylabel(r"$N$ (values $<0.1$ shown at 0.1)")
    a.set_title(name, pad=3, color=INK); label(a, "ab"[j]); grid(a)
    if j == 0:
        h, l = a.get_legend_handles_labels()
        fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 0.955), ncol=5, frameon=False, handletextpad=.3,
                   columnspacing=1.0, markerscale=1.8, fontsize=6.8)

# ---- (c), (d): against scaled Jacobi constant
STY = {9.5e-4: dict(marker="o", color=INK, label=r"$\mu=9.5\times10^{-4}$"),
       3e-4: dict(marker="s", color=INK2, label=r"$\mu=3\times10^{-4}$")}
ac = fig.add_subplot(gs[1, 0]); ad = fig.add_subplot(gs[1, 1])
for mu, D in data.items():
    st = STY[mu]; fill = st["color"] if mu == 9.5e-4 else "white"
    ac.scatter(D["x"], np.clip(D["N"], .1, None), s=7, marker=st["marker"], facecolors=fill, edgecolors=st["color"],
               lw=.5, label=st["label"], zorder=3)
    reg = D["N"] < NREG; ch = D["N"] > NCH
    ad.scatter(D["x"][reg], D["dH"][reg], s=8, marker=st["marker"], facecolors=fill, edgecolors=st["color"], lw=.5,
               label=st["label"] + ", regular", zorder=3)
    ad.scatter(D["x"][ch], np.clip(D["dH"][ch], .04, None), s=5, marker="x", color=st["color"], lw=.4, alpha=.5,
               label=st["label"] + ", chaotic", zorder=2)
for a in (ac, ad):
    a.axvline(1, color=INK, ls=":", lw=.8); a.set_xlim(-1.3, 7.5); grid(a)
    a.set_xlabel(r"scaled Jacobi constant $(C-3)/\mu$")
ac.set_yscale("log"); ac.set_ylim(.1, 3e3)
for y in (NREG, NCH): ac.axhline(y, color=INK2, ls="--", lw=.6)
ac.set_ylabel(r"$N$"); ac.set_title("Onset in scaled energy", pad=3, color=INK)
ac.legend(loc="lower right", frameon=False, markerscale=1.6, handletextpad=.2)
label(ac, "c")
ad.set_yscale("log"); ad.set_ylim(.04, 40)
ad.axhspan(5.5, 6.2, color="#d9d9d9", zorder=0); ad.text(7.3, 4.2, r"5.5–6.2 $r_H$", ha="right", va="top", fontsize=6.5, color=INK)
ad.set_ylabel(r"closest approach to planet / $r_H$"); ad.set_title("Onset in distance from the planet", pad=3, color=INK)
from matplotlib.lines import Line2D
ad.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, mfc=INK, mec=INK, label=r"$\mu=9.5\times10^{-4}$, regular"),
                   Line2D([], [], ls="", marker="s", ms=4, mfc="white", mec=INK2, label=r"$\mu=3\times10^{-4}$, regular"),
                   Line2D([], [], ls="", marker="x", ms=4, color=INK2, label=r"chaotic ($N>10$)")],
          loc="lower left", bbox_to_anchor=(0.0, 0.08), frameon=True, facecolor="white", edgecolor="none", framealpha=.92,
          handletextpad=.3, fontsize=6.5)
label(ad, "d")

fig.savefig("fig_chaos_threshold.png", dpi=300, bbox_inches="tight")
fig.savefig("fig_chaos_threshold.pdf", bbox_inches="tight")
for mu, D in data.items():
    lo, hi = regular_core(D); b = L3_boundary(mu)
    print(f"mu={mu:g}: {len(D['N'])} runs; regular core r0 in [{lo:.4f}, {hi:.4f}]; C=C_L3 at r0 = {b[0]:.4f}, {b[1]:.4f}")
print("wrote fig_chaos_threshold.png and .pdf")
