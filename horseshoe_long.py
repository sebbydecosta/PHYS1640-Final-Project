import numpy as np, time, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cr3bp import rk45, lyapunov, jacobi, delta_C
from explore2 import ic

mu = 9.5e-4; T = 20000; d0 = 1e-6
runs = {  # label: (r0, theta0 deg)
    "A: r=1.050, θ=60°": (1.050, 60),
    "B: r=1.055, θ=60°": (1.055, 60),
    "C: r=1.045, θ=60°": (1.045, 60),
    "D: r=1.050, θ=65°": (1.050, 65),
}
res = {}
for lab, (r, th) in runs.items():
    s0 = ic(r, np.radians(th)); t0 = time.time()
    t, S = rk45(s0, T, rtol=1e-11, atol=1e-13, mu=mu, n_out=40000)
    d2 = np.hypot(S[:,0]-1+mu, S[:,1]); R = np.hypot(S[:,0], S[:,1])
    tl, lam = lyapunov(s0, T, d0=d0, mu=mu, renorm_dt=1.0)
    res[lab] = (tl, lam, S, t)
    n = len(lam)
    print(f"{lab} C={jacobi(s0,mu):.5f} | R[{R.min():.3f},{R.max():.3f}] min d2={d2.min():.3f} maxdC={delta_C(S,mu).max():.1e}"
          f" | lam@T/8,T/4,T/2,T = {lam[n//8-1]:.4f} {lam[n//4-1]:.4f} {lam[n//2-1]:.4f} {lam[-1]:.4f}"
          f" | lam*t@T = {lam[-1]*T:.1f} | {time.time()-t0:.0f}s")

fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
for lab, (tl, lam, S, t) in res.items():
    ax[0].loglog(tl, lam, label=lab, lw=1)
ax[0].loglog(tl, 2/tl, "k--", lw=.8, label=r"$\propto 1/t$ guide")
ax[0].set_xlabel("$t$"); ax[0].set_ylabel(r"running $\lambda$"); ax[0].legend(fontsize=7); ax[0].grid(alpha=.25)
ax[0].set_title("Finite-time Lyapunov estimate (horseshoe)")
for lab, (tl, lam, S, t) in res.items():
    R = np.hypot(S[:,0], S[:,1]); ax[1].plot(t, np.degrees(np.arctan2(S[:,1], S[:,0])), lw=.3, label=lab)
ax[1].set_xlim(0, 3000); ax[1].set_xlabel("$t$"); ax[1].set_ylabel("azimuth in rotating frame (deg)")
ax[1].set_title("Libration (first 3000 time units)"); ax[1].grid(alpha=.25)
plt.tight_layout(); plt.savefig("fig_horseshoe_long.png", dpi=200)
