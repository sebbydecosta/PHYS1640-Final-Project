"""Fig. 2 of the paper: regular vs chaotic orbits, and why the Jacobi constant does not decide.

Top row (a-d): orbit gallery in the rotating frame - tadpole, horseshoe, scattering orbit, and a
DRO around the planet. The scattering orbit and the DRO share C = 3.00262. These short orbits
(T = 600 and T = 10) are re-integrated here in a few seconds, exactly as in make_figures.py and
fig_dro.py; every other panel only reads saved data.
Bottom row: (e) separation of nearby trajectories, (f) Benettin lambda(t), (g) fixed-C map.

Reads: div_tadpole.npz, div_horseshoe.npz, div_chaotic.npz      (divergence_run.py)
       lam_tadpole.npz, lam_horseshoe.npz                        (lambda_run.py)
       chaotic_1.07.npz                                          (chaotic_run.py)
       dro_lam_3.00262.npz                                       (dro_lambda.py)
       lyapmap_+_-.npz, lyapmap_+_+.npz                          (lyap_map_run.py)
Writes: fig_regular_chaotic.png (300 dpi) and fig_regular_chaotic.pdf (vector, for LaTeX).
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cr3bp import rk45, jacobi
from explore2 import ic

mu = 9.5e-4; rH = (mu/3)**(1/3)
# categorical slots 1-4 in fixed order (validated: CVD and normal-vision separation pass on white);
# curves are also direct-labeled because slots 2-4 are below 3:1 contrast on white
COL = {"tadpole": "#257de0", "horseshoe": "#f47230", "scatter": "#00b894", "dro": "#f2a600"}
INK, INK2, GRID = "#1a1a1a", "#666666", "#e5e5e5"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "lines.linewidth": 1.3, "font.family": "serif", "mathtext.fontset": "cm"})

def grid(a): a.grid(color=GRID, lw=.5); a.set_axisbelow(True)
def label(a, s): a.text(0.03, 0.96, s, transform=a.transAxes, ha="left", va="top", fontsize=9, fontweight="bold", color=INK,
                         bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"), zorder=10)

fig = plt.figure(figsize=(7.0, 4.9))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.25], hspace=.32)
top = gs[0].subgridspec(1, 4, wspace=.12); bot = gs[1].subgridspec(1, 3, wspace=.36)

# ---- (a)-(c) co-orbital orbits, (d) DRO
L = {"$L_1$": (1-mu-(mu/3)**(1/3), 0), "$L_2$": (1-mu+(mu/3)**(1/3), 0), "$L_3$": (-1-5*mu/12, 0),
     "$L_4$": (.5-mu, np.sqrt(3)/2), "$L_5$": (.5-mu, -np.sqrt(3)/2)}
orbits = [("tadpole", 1.03, "Tadpole"), ("horseshoe", 1.05, "Horseshoe"), ("scatter", 1.07, "Scattering")]
for j, (key, r0, name) in enumerate(orbits):
    a = fig.add_subplot(top[j]); s0 = ic(r0, np.radians(60))
    _, S = rk45(s0, 600, rtol=1e-11, atol=1e-13, mu=mu, n_out=30000)
    a.plot(S[:, 0], S[:, 1], color=COL[key], lw=.45)
    a.plot(-mu, 0, "o", color=INK2, ms=5); a.plot(1-mu, 0, "o", color=INK, ms=2.5)
    for k, (lx, ly) in L.items():
        if k in ("$L_1$", "$L_2$"): continue
        a.plot(lx, ly, "+", color=INK, ms=4, mew=.8); a.annotate(k, (lx, ly), (2, 2), textcoords="offset points", fontsize=6.5, color=INK)
    a.set_aspect("equal"); a.set_xlim(-1.45, 1.45); a.set_ylim(-1.45, 1.45)
    a.set_xticks([-1, 0, 1]); a.set_yticks([-1, 0, 1]); a.tick_params(labelleft=(j == 0))
    a.set_xlabel("$x$", labelpad=1)
    if j == 0: a.set_ylabel("$y$", labelpad=1)
    a.set_title(f"{name}, $r_0$={r0}" + (f"\n$C$ = {jacobi(s0, mu):.5f}" if key == "scatter" else f"\n$C$ = {jacobi(s0, mu):.5f}"), pad=3, color=INK)
    label(a, "abc"[j]); grid(a)
a = fig.add_subplot(top[3])
D = np.load("dro_lam_3.00262.npz"); s0 = D["s0"]
_, S = rk45(s0, 10, rtol=1e-11, atol=1e-13, mu=mu, n_out=4000)
a.plot((S[:, 0]-(1-mu))/rH, S[:, 1]/rH, color=COL["dro"], lw=1.2)
th = np.linspace(0, 2*np.pi, 200); a.plot(np.cos(th), np.sin(th), color=INK2, ls="--", lw=.7)
a.text(0.72, -0.98, "$r_H$", fontsize=7, color=INK2)
a.plot(0, 0, "o", color=INK, ms=3)
a.set_aspect("equal"); a.set_xlim(-1.25, 1.25); a.set_ylim(-1.25, 1.25)
a.set_xlabel(r"$(x-1+\mu)/r_H$", labelpad=1); a.set_ylabel(r"$y/r_H$", labelpad=0)
a.yaxis.set_label_position("right"); a.yaxis.tick_right()
a.set_title(f"Retrograde orbit (DRO)\n$C$ = {jacobi(s0, mu):.5f}", pad=3, color=INK)
label(a, "d"); grid(a)

# ---- (e) separation of nearby trajectories
a = fig.add_subplot(bot[0])
for key, f, name in [("tadpole", "div_tadpole.npz", "tadpole"), ("horseshoe", "div_horseshoe.npz", "horseshoe"),
                     ("scatter", "div_chaotic.npz", "scattering")]:
    Dv = np.load(f); t, dr = Dv["t"][1:], Dv["dr"][:, 1:]
    g = np.exp(np.log(dr).mean(axis=0))                       # geometric mean over the 4 offset directions
    a.loglog(t, g, color=COL[key], lw=.8, label=name)
    if key == "tadpole":
        w = t > 100; p, b = np.polyfit(np.log(t[w]), np.log(g[w]), 1)
        fit = (np.array([30, t[-1]]), p, b)
tt, p, b = fit
a.loglog(tt, np.exp(b)*tt**p, color=INK, ls="--", lw=.9, label=rf"fit $\propto t^{{{p:.2f}}}$")
a.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), frameon=False, handlelength=1.6, borderaxespad=0.3)
a.axhline(1e-6, color=INK2, ls=":", lw=.7)
a.set_xlim(1, 1e4); a.set_ylim(3e-7, 30)
a.set_xlabel("$t$"); a.set_ylabel(r"$\Delta r(t)$")
a.set_title(r"Separation from $\Delta r_0=10^{-6}$", pad=3, color=INK); label(a, "e"); grid(a)

# ---- (f) Benettin lambda(t)
a = fig.add_subplot(bot[1])
runs = [("tadpole", "lam_tadpole.npz", "tadpole"), ("dro", "dro_lam_3.00262.npz", "DRO"),
        ("horseshoe", "lam_horseshoe.npz", "horseshoe"), ("scatter", "chaotic_1.07.npz", "scattering")]
for key, f, name in runs:
    Dl = np.load(f); t, lam = Dl["tl"], Dl["lam"]
    a.loglog(t, lam, color=COL[key], lw=1, label=name + (r" ($C$=3.00262)" if key in ("dro", "scatter") else ""))
tt = np.logspace(np.log10(3), np.log10(2e4), 50)
a.loglog(tt, np.log(tt)/tt, color=INK, ls="--", lw=.9, label=r"$\ln t\,/\,t$ (linear separation)")
a.legend(loc="lower left", frameon=False, handlelength=1.6, borderaxespad=0.3)
a.set_xlim(1, 2e4); a.set_ylim(1e-4, 1)
a.set_xlabel("$t$"); a.set_ylabel(r"running $\lambda(t)$")
a.set_title(r"Benettin estimate, $T=2\times10^4$", pad=3, color=INK); label(a, "f"); grid(a)

# ---- (g) fixed-C map
a = fig.add_subplot(bot[2])
R = np.load("lyapmap_+_-.npz"); P = np.load("lyapmap_+_+.npz"); T = float(R["T"])
a.semilogy(R["d"], R["lamT"], "o-", color=INK, ms=3, lw=.6, label="retrograde starts")
a.semilogy(P["d"], P["lamT"], "s-", color=INK2, mfc="white", ms=3, lw=.6, label="prograde starts")
a.axhline(10/T, color=INK, ls="--", lw=.8); a.text(0.198, 10/T*0.62, "regular level $10/T$", ha="right", va="top", fontsize=6.5, color=INK)
a.axvline(rH, color=INK2, ls=":", lw=.8); a.text(rH*1.04, 1.25e-3, "$r_H$", fontsize=7, color=INK2)
d_dro = abs(s0[0]-(1-mu))
a.plot(d_dro, 2.2e-3, "^", color=COL["dro"], ms=6, mec=INK, mew=.4); a.text(d_dro, 1.5e-3, "DRO", ha="center", va="top", fontsize=6.5, color=INK)
a.set_ylim(1e-3, 1.5); a.set_xlim(0.015, 0.205)
a.set_xlabel("start distance from planet"); a.set_ylabel(rf"$\lambda$ at $T$={T:.0f}")
a.set_title(r"Fixed $C=3.00262$ (outer side)", pad=3, color=INK); label(a, "g"); grid(a)
a.legend(loc="upper right", frameon=False, handlelength=1.5, borderaxespad=0.3)

fig.savefig("fig_regular_chaotic.png", dpi=300, bbox_inches="tight")
fig.savefig("fig_regular_chaotic.pdf", bbox_inches="tight")
print("wrote fig_regular_chaotic.png and .pdf")
