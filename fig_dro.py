import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
mu = 9.5e-4
D = {c: np.load(f"dro_{c}.npz") for c in ["3.00262", "2.9998", "2.992"]}
K = np.load("chaotic_1.07.npz")
from cr3bp import rk45
from explore2 import ic
# dense re-integration for the trajectory panels (stored arrays are sampled too coarsely: dt=0.5 vs DRO period ~1.8)
_, KS = rk45(ic(1.07, np.radians(60)), 400, rtol=1e-11, atol=1e-13, mu=mu, n_out=40000)
DS = {c: rk45(D[c]["s0"], 60, rtol=1e-11, atol=1e-13, mu=mu, n_out=6000)[1] for c in D}
cols = {"3.00262": "C0", "2.9998": "C2", "2.992": "C4"}
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": .25})
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))

# (a) context: chaotic orbit (same C as first DRO) vs the planet
ax[0].plot(KS[:, 0], KS[:, 1], color="gray", lw=.4, label=r"chaotic, $C$=3.00262")
ax[0].plot(-mu, 0, "o", color="gold", ms=7); ax[0].plot(1-mu, 0, "o", color="C1", ms=4)
ax[0].add_patch(plt.Rectangle((1-mu-.13, -.13), .26, .26, fill=False, ec="r", lw=.8))
ax[0].set_aspect("equal"); ax[0].set_xlim(-1.5, 1.5); ax[0].set_ylim(-1.5, 1.5)
ax[0].set_xlabel("$x$"); ax[0].set_ylabel("$y$"); ax[0].legend(loc="lower left", fontsize=7)
ax[0].set_title("(a) Chaotic orbit at the same $C$")

# (b) zoom near the planet: the three DROs
for c, d in D.items():
    ax[1].plot(DS[c][:, 0]-(1-mu), DS[c][:, 1], color=cols[c], lw=.8, label=f"DRO, $C$={c}")
ax[1].plot(0, 0, "o", color="C1", ms=5)
ax[1].set_aspect("equal"); ax[1].set_xlabel(r"$x-(1-\mu)$"); ax[1].set_ylabel("$y$")
ax[1].legend(fontsize=7, loc="upper right"); ax[1].set_title("(b) DROs about the planet (zoom)")
ax[1].set_xlim(-.13, .13); ax[1].set_ylim(-.13, .13)

# (c) running Lyapunov estimate
ax[2].loglog(K["tl"], K["lam"], color="gray", lw=1.2, label=r"chaotic, $C$=3.00262")
for c, d in D.items():
    ax[2].loglog(d["tl"], d["lam"], color=cols[c], lw=1, label=f"DRO, $C$={c}")
tt = np.array([1, 2e4]); ax[2].loglog(tt, 10/tt, "k--", lw=.8, label=r"$\propto 1/t$")
ax[2].set_xlabel("$t$"); ax[2].set_ylabel(r"running $\lambda$"); ax[2].legend(fontsize=6.5)
ax[2].set_title("(c) Finite-time Lyapunov exponent")
plt.tight_layout(); plt.savefig("fig_dro.png", dpi=200)
