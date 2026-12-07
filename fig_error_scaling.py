import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
Tp, Ch = np.load("errscale_tadpole.npz"), np.load("errscale_chaotic.npz")
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": .25})
fig, ax = plt.subplots(1, 3, figsize=(12, 3.7))
eps_floor = 2.22e-16 * 3.0

# (a) dC(t), tadpole
for dt, c in [(0.25, "C0"), (0.0625, "C1"), (0.015625, "C2")]:
    ax[0].semilogy(Tp[f"rk4_t_{dt}"], np.clip(Tp[f"rk4_dc_{dt}"], 1e-17, None), color=c, lw=.8, label=f"RK4, $\\Delta t$={dt:g}")
ax[0].semilogy(Tp["rk45_t"], np.clip(Tp["rk45_dc"], 1e-17, None), color="k", lw=.8, label="RK45, rtol=1e-9")
ax[0].axhline(eps_floor, color="gray", ls=":", lw=1)
ax[0].set_xlabel("$t$"); ax[0].set_ylabel(r"$|C(t)-C(0)|$"); ax[0].set_ylim(1e-17, 1e-5)
ax[0].legend(fontsize=7, loc="upper left"); ax[0].set_title("(a) Drift of the Jacobi constant (tadpole)", fontsize=9)

# (b) max dC vs dt
dts = Tp["dts"]
ax[1].loglog(dts, Tp["rk4_max"], "o-", label="RK4, tadpole")
ax[1].loglog(Ch["dts"], Ch["rk4_max"], "s--", color="C3", label="RK4, chaotic")
g = np.array([dts.min()*2, dts.max()]); ax[1].loglog(g, 2e-7*(g/0.5)**4, "k--", lw=.8, label=r"$\propto\Delta t^{4}$")
ax[1].axhline(eps_floor, color="gray", ls=":", lw=1); ax[1].text(dts.min()*1.1, eps_floor*1.5, r"$\epsilon_{mach}\cdot C$", fontsize=7, color="gray")
ax[1].set_xlabel(r"step size $\Delta t$"); ax[1].set_ylabel(r"$\max_t|C(t)-C(0)|$"); ax[1].legend(fontsize=7)
ax[1].set_title("(b) Fixed-step error vs step size", fontsize=9)

# (c) cost vs error
ax[2].loglog(Tp["rk4_cost"], Tp["rk4_max"], "o-", label="RK4, tadpole")
ax[2].loglog(Tp["rk45_cost"], Tp["rk45_max"], "^-", color="C2", label="RK45, tadpole")
ax[2].loglog(Ch["rk4_cost"], Ch["rk4_max"], "s--", color="C3", label="RK4, chaotic")
ax[2].loglog(Ch["rk45_cost"], Ch["rk45_max"], "v--", color="C4", label="RK45, chaotic")
ax[2].axhline(eps_floor, color="gray", ls=":", lw=1)
ax[2].set_xlabel("right-hand-side evaluations"); ax[2].set_ylabel(r"$\max_t|C(t)-C(0)|$"); ax[2].legend(fontsize=7)
ax[2].set_title("(c) Accuracy vs cost", fontsize=9)
plt.tight_layout(); plt.savefig("fig_error_scaling.png", dpi=200)

# observed convergence order for the tadpole (successive halvings, truncation regime only)
m = np.array(Tp["rk4_max"]); 
for i in range(len(m)-1):
    if m[i+1] > 1e-13: print(f"dt {dts[i]:.4g} -> {dts[i+1]:.4g}: observed order {np.log2(m[i]/m[i+1]):.2f}")
