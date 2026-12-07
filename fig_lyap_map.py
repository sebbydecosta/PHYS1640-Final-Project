import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
mu = 9.5e-4; rH = (mu/3)**(1/3)
F = {k: np.load(f"lyapmap_{k}.npz") for k in ["+_-", "-_+", "+_+", "-_-"]}
T = float(F["+_-"]["T"]); C = float(F["+_-"]["C"]); guide = 10/T
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
for a, side, (kr, kp), title in [(ax[0], "outer side of planet ($x>1-\\mu$)", ("+_-", "+_+"), "outer"),
                                 (ax[1], "inner side of planet ($x<1-\\mu$)", ("-_+", "-_-"), "inner")]:
    r, p = F[kr], F[kp]
    a.semilogy(r["d"], r["lamT"], "o-", ms=3, lw=.7, color="C0", label="retrograde start")
    a.semilogy(p["d"], p["lamT"], "s-", ms=3, lw=.7, color="C3", label="prograde start")
    a.axhline(guide, color="k", ls="--", lw=.8, label=r"regular level $\sim 10/T$")
    a.axvline(rH, color="gray", ls=":", lw=1); a.text(rH*1.03, 2e-3, "Hill radius", fontsize=7, color="gray", rotation=90, va="bottom")
    a.set_xlabel("distance from planet along the $x$-axis"); a.set_title(side, fontsize=9); a.grid(alpha=.25, which="both")
ax[0].set_ylabel(rf"$\lambda$ at $T$={T:.0f}"); ax[0].legend(fontsize=7, loc="lower right")
fig.suptitle(rf"Finite-time Lyapunov exponent at fixed $C$={C}  (starts on the $x$-axis, $v_x$=0)", fontsize=10)
plt.tight_layout(rect=[0, 0, 1, .95]); plt.savefig("fig_lyap_map.png", dpi=200)

for k, F_ in F.items():
    lam, ratio = F_["lamT"], F_["lamT"]/F_["lamHalf"]
    chaotic = (lam > 3*guide) & (ratio > 0.7)
    print(f"{k}: n={len(lam)}  chaotic(lam>{3*guide:.4f} & ratio>0.7)={chaotic.sum()}  regular(lam<{1.5*guide:.4f})={(lam<1.5*guide).sum()}  ambiguous={len(lam)-chaotic.sum()-(lam<1.5*guide).sum()}")
    d = F_["d"]
    print("   d of regular:", np.round(d[lam < 1.5*guide], 3)[:50].tolist())
