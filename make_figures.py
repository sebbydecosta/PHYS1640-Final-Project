import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cr3bp import rk45, lyapunov, jacobi, delta_C
from explore2 import ic

mu = 9.5e-4  # Sun-Jupiter
cases = {  # name: (r0, theta0 [deg]) -- circular-Kepler start in rotating frame
    "Tadpole":    (1.03, 60),
    "Horseshoe":  (1.05, 60),
    "Chaotic":    (1.07, 60),
}
T_traj, T_div = 600, 1000
d0 = 1e-6
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": .25})

# ---- Fig 1: trajectories
fig, ax = plt.subplots(1, 3, figsize=(10, 3.4))
Ls = {"L1": (1-mu-(mu/3)**(1/3), 0), "L2": (1-mu+(mu/3)**(1/3), 0),
      "L3": (-1-5*mu/12, 0), "L4": (.5-mu, np.sqrt(3)/2), "L5": (.5-mu, -np.sqrt(3)/2)}
for a, (name, (r, th)) in zip(ax, cases.items()):
    s0 = ic(r, np.radians(th))
    t, S = rk45(s0, T_traj, rtol=1e-11, atol=1e-13, mu=mu, n_out=30000)
    a.plot(S[:, 0], S[:, 1], lw=.4, color="C0")
    a.plot(-mu, 0, "o", color="gold", ms=7); a.plot(1-mu, 0, "o", color="C1", ms=4)
    for k, (lx, ly) in Ls.items():
        a.plot(lx, ly, "k+", ms=5); a.annotate(k, (lx, ly), (3, 3), textcoords="offset points", fontsize=7)
    a.set_aspect("equal"); a.set_xlim(-1.5, 1.5); a.set_ylim(-1.5, 1.5)
    a.set_title(f"{name}  ($C$={jacobi(s0, mu):.4f})"); a.set_xlabel("$x$"); a.set_ylabel("$y$")
plt.tight_layout(); plt.savefig("fig_trajectories.png", dpi=200); plt.close()

# ---- Fig 2: divergence + running Lyapunov estimate
fig, ax = plt.subplots(1, 2, figsize=(8, 3.4))
for name, (r, th) in cases.items():
    s0 = ic(r, np.radians(th)); s1 = s0 + np.array([d0, 0, 0, 0])
    t, A = rk45(s0, T_div, rtol=1e-12, atol=1e-14, mu=mu, n_out=4000)
    _, B = rk45(s1, T_div, rtol=1e-12, atol=1e-14, mu=mu, n_out=4000)
    ax[0].semilogy(t, np.hypot(*(A[:, :2]-B[:, :2]).T), lw=.8, label=name)
    tl, lam = lyapunov(s0, T_div, d0=d0, mu=mu, renorm_dt=1.0)
    ax[1].plot(tl, lam, label=name)
    print(f"{name}: lambda(T={T_div}) = {lam[-1]:.4f}  (T/2: {lam[len(lam)//2-1]:.4f})")
ax[0].set_xlabel("$t$"); ax[0].set_ylabel(r"$\Delta r(t)$"); ax[0].legend(); ax[0].set_title("Separation of nearby trajectories")
ax[1].set_xlabel("$t$"); ax[1].set_ylabel(r"running $\lambda$ estimate"); ax[1].set_ylim(0, .15); ax[1].legend(); ax[1].set_title("Benettin finite-time Lyapunov exponent")
plt.tight_layout(); plt.savefig("fig_divergence.png", dpi=200); plt.close()
