import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
runs = [("lam_tadpole.npz", "Tadpole ($r_0$=1.03)", "C0"),
        ("lam_bigtadpole.npz", "Large tadpole ($r_0$=1.045)", "C2"),
        ("lam_horseshoe.npz", "Horseshoe ($r_0$=1.05)", "C1"),
        ("chaotic_1.07.npz", "Scattering ($r_0$=1.07)", "C3")]
plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
for f, lab, c in runs:
    D = np.load(f); ax[0].loglog(D["tl"], D["lam"], color=c, lw=1.1, label=lab)
    print(f"{lab}: lambda(T=20000) = {D['lam'][-1]:.5f}, lambda*T = {D['lam'][-1]*D['tl'][-1]:.1f}")
tt = np.array([1, 2e4]); ax[0].loglog(tt, 10/tt, "k--", lw=.8, label=r"$\propto 1/t$ (regular)")
ax[0].set_xlabel("$t$"); ax[0].set_ylabel(r"running $\lambda(t)$"); ax[0].set_ylim(1e-4, 3)
ax[0].legend(fontsize=7, loc="lower left"); ax[0].grid(alpha=.25, which="both")
ax[0].set_title(r"(a) Benettin finite-time Lyapunov exponent, $T=2\times10^4$", fontsize=9)

B = np.load("bt_benettin.npz"); t, lam = B["t"], B["lam"]
ax[1].semilogx(t, lam*t, color="C2", lw=1.1, label=r"large tadpole, $\lambda t$ (renormalized every 10)")
ax[1].semilogx(t, np.log(t) + (lam*t)[np.searchsorted(t, 1e3)] - np.log(1e3), "k--", lw=.8, label=r"$\ln t$ + const (linear separation)")
ax[1].set_xlabel("$t$"); ax[1].set_ylabel(r"accumulated stretching $\lambda t = \sum\ln(d_i/d_0)$")
ax[1].legend(fontsize=7, loc="upper left"); ax[1].grid(alpha=.25, which="both")
ax[1].set_title(r"(b) Large tadpole to $T=2\times10^5$", fontsize=9)
plt.tight_layout(); plt.savefig("fig_lambda_vs_t.png", dpi=200)
for tq in [1e4, 2e4, 5e4, 1e5, 1.5e5, 2e5]:
    i = np.searchsorted(t, tq) - 1; print(f"  t={t[i]:.0f}: lambda={lam[i]:.6f}  lambda*t={lam[i]*t[i]:.1f}  ln t={np.log(t[i]):.1f}")
