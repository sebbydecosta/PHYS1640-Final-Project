import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
cases = [("tadpole", "Tadpole ($r_0$=1.03), regular"), ("bigtadpole", "Large tadpole ($r_0$=1.045), regular"),
         ("horseshoe", "Horseshoe ($r_0$=1.05), weakly chaotic"), ("chaotic", "Scattering orbit ($r_0$=1.07), chaotic")]
def benettin_at(fname, t_ref=1e4):
    """Running Benettin lambda at t_ref from a saved lambda(t) series (cr3bp.lyapunov output)."""
    D = np.load(fname); return float(D["lam"][np.searchsorted(D["tl"], t_ref) - 1])
# reference slopes: running lambda at t=1e4 (same orbits, same Benettin settings)
BENETTIN = {'horseshoe': benettin_at("lam_horseshoe.npz"),   # from lambda_run.py horseshoe
            'chaotic': benettin_at("chaotic_1.07.npz")}      # from chaotic_run.py
XMAX = {'horseshoe': 2000, 'chaotic': 600}
fig, axs = plt.subplots(2, 2, figsize=(10, 6.4), sharey=True)
for a, (name, title) in zip(axs.ravel(), cases):
    D = np.load(f"div_{name}.npz"); t, dr = D["t"], D["dr"]
    for k in range(4): a.semilogy(t, dr[k], lw=.4, alpha=.7, color=f"C{k}")
    L = np.log(dr).mean(axis=0)                       # log-mean over the 4 offset directions
    # convergence check: compare tight-tolerance rerun only before first reaching 1e-2
    first = np.argmax(dr[0] >= 1e-2) if (dr[0] >= 1e-2).any() else len(t)
    pre = slice(1, first)
    rel = np.max(np.abs(D["dr_chk"][pre] - dr[0][pre]) / dr[0][pre]) if first > 1 else np.nan
    if name in ("horseshoe", "chaotic"):
        gm = np.exp(L); i1 = np.argmax(gm >= 1e-1)          # growth phase ends when separation reaches orbit scale/10
        w = (t >= 5) & (np.arange(len(t)) <= i1)
        lam, b = np.polyfit(t[w], L[w], 1)
        a.semilogy(t[w], np.exp(b + lam*t[w]), "k--", lw=1.4, label=rf"fit $t\in$[5,{t[i1]:.0f}]: $\lambda$={lam:.3f}")
        lb = BENETTIN[name]; t0 = t[w][0]
        a.semilogy(t[w], gm[w][0]*np.exp(lb*(t[w]-t0)), "k:", lw=1.4, label=rf"Benettin, $T$=10$^4$: $\lambda$={lb:.3f}")
        a.set_xlim(0, XMAX[name])
        print(f"{name}: fit over t=[5,{t[i1]:.0f}] (until log-mean dr = 0.1): lambda={lam:.4f}  vs Benettin {lb:.4f}; tol-check rel diff before 1e-2: {rel:.1e}")
    else:
        w = t > 100
        p, b = np.polyfit(np.log(t[w]), L[w], 1)
        a.semilogy(t[w], np.exp(b)*t[w]**p, "k--", lw=1.2, label=rf"fit: $\Delta r\propto t^{{{p:.2f}}}$")
        print(f"{name}: power-law fit t>100: exponent p={p:.2f}; final log-mean dr={np.exp(L[-1]):.2e}; tol-check rel diff: {rel:.1e}")
    a.axhline(1e-6, color="gray", ls=":", lw=.8)
    a.set_title(title, fontsize=9); a.legend(fontsize=7, loc="lower right"); a.grid(alpha=.25)
for a in axs.ravel(): a.set_xlabel("$t$")
for a in axs[:, 0]: a.set_ylabel(r"$\Delta r(t)$")
fig.suptitle(r"Separation of trajectories started $\Delta r_0=10^{-6}$ apart (4 offset directions)", fontsize=10)
plt.tight_layout(rect=[0, 0, 1, .96]); plt.savefig("fig_divergence_long.png", dpi=200)
