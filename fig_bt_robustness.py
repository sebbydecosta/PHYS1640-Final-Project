import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
runs = [("bt_benettin.npz", r"baseline: rtol=$10^{-12}$, $d_0=10^{-6}$", "C2", "-"),
        ("bt_benettin_tol13.npz", r"rtol=$10^{-13}$, $d_0=10^{-6}$", "C0", "-"),
        ("bt_benettin_d0e-8.npz", r"rtol=$10^{-12}$, $d_0=10^{-8}$", "C3", "-"),
        ("bt_benettin_d0e-5.npz", r"rtol=$10^{-12}$, $d_0=10^{-5}$", "C4", "-")]
fig, ax = plt.subplots(figsize=(6.5, 4))
def smooth(y, n=200): return np.convolve(y, np.ones(n)/n, mode="same")   # ~2000 time units, about 1.3 libration periods
for f, lab, c, ls in runs:
    D = np.load(f); t, s = D["t"], D["lam"]*D["t"]
    ax.semilogx(t, s, color=c, lw=.3, alpha=.25); ax.semilogx(t[200:-200], smooth(s)[200:-200], color=c, lw=1.4, ls=ls, label=lab)
    idx = [np.searchsorted(t, x) - 1 for x in (5e4, 1e5, 1.5e5, 2e5)]
    print(f"{f}: lambda*t at 5e4,1e5,1.5e5,2e5 = " + ", ".join(f"{s[i]:.1f}" for i in idx)
          + f";  late slope d(lambda t)/dt over [1.2e5,2e5] = {np.polyfit(t[(t>1.2e5)], s[(t>1.2e5)], 1)[0]:.2e}")
B = np.load("bt_benettin.npz"); t = B["t"]
ax.semilogx(t, np.log(t) + (B["lam"]*t)[np.searchsorted(t, 1e3)] - np.log(1e3), "k--", lw=.8, label=r"$\ln t$ + const")
ax.set_xlabel("$t$"); ax.set_ylabel(r"accumulated stretching $\lambda t$")
ax.set_title("Large tadpole: robustness of the late-time stretching", fontsize=9)
ax.legend(fontsize=7, loc="upper left"); ax.grid(alpha=.25, which="both")
plt.tight_layout(); plt.savefig("fig_bt_robustness.png", dpi=200)
