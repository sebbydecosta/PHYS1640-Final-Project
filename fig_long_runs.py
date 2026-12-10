import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = np.load("longruns_all.npy"); T1, T2 = 1500, 10000
x, y, col, mk = [], [], [], []
for C, side, vs, d, l8, l4, l2, l1, mind, n in R:
    tag = "" if C == 3.00262 else "2.992_"
    F = np.load(f"lyapmap_{tag}{'+' if side > 0 else '-'}_{'+' if vs > 0 else '-'}.npz")
    i = np.argmin(abs(F["d"] - d)); x.append(F["lamT"][i]); y.append(l1)
    col.append("C0" if C == 3.00262 else "C1"); mk.append("x" if mind < 0.005 else "o")
x, y = np.array(x), np.array(y)
fig, ax = plt.subplots(figsize=(5, 4.2))
for c, lab in [("C0", "C = 3.00262"), ("C1", "C = 2.992")]:
    for m in ["o", "x"]:
        sel = np.array([(ci == c and mi == m) for ci, mi in zip(col, mk)])
        if sel.any(): ax.loglog(x[sel], y[sel], m, color=c, ms=5 if m == "o" else 6,
                                label=lab + ("" if m == "o" else " (near-collision)"))
g = np.array([4e-3, 1.5e-1])
ax.loglog(g, g, "k--", lw=.8, label=r"$\lambda$ unchanged (chaotic)")
ax.loglog(g, g*T1/T2, "k:", lw=1, label=r"$\lambda\propto1/T$ (regular)")
ax.set_xlabel(r"$\lambda$ at $T$=1500 (map)"); ax.set_ylabel(r"$\lambda$ at $T$=10000")
ax.legend(fontsize=7, loc="upper left"); ax.grid(alpha=.25, which="both")
ax.set_title("Previously ambiguous starts, rerun to $T$=10000", fontsize=9)
plt.tight_layout(); plt.savefig("fig_long_runs.png", dpi=200)
print("ratio y/x: min %.2f median %.2f max %.2f  (regular would be %.2f)" % ((y/x).min(), np.median(y/x), (y/x).max(), T1/T2))
