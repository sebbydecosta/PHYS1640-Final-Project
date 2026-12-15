import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
mu = 9.5e-4; rH = (mu/3)**(1/3)
Cs = [("3.00262", ""), ("2.992", "2.992_")]
fig, ax = plt.subplots(2, 2, figsize=(10, 6.2), sharex=True, sharey=True)
for row, (Cname, tag) in enumerate(Cs):
    F = {k: np.load(f"lyapmap_{tag}{k}.npz") for k in ["+_-", "-_+", "+_+", "-_-"]}
    T = float(F["+_-"]["T"]); guide = 10/T
    for col, (side, (kr, kp)) in enumerate([("outer side ($x>1-\\mu$)", ("+_-", "+_+")), ("inner side ($x<1-\\mu$)", ("-_+", "-_-"))]):
        a = ax[row, col]; r, p = F[kr], F[kp]
        a.semilogy(r["d"], r["lamT"], "o-", ms=3, lw=.7, color="C0", label="retrograde start")
        a.semilogy(p["d"], p["lamT"], "s-", ms=3, lw=.7, color="C3", label="prograde start")
        a.axhline(guide, color="k", ls="--", lw=.8, label=r"regular level $\sim10/T$")
        a.axvline(rH, color="gray", ls=":", lw=1); a.grid(alpha=.25, which="both")
        a.set_title(f"$C$={Cname}, {side}", fontsize=9)
        reg = r["d"][r["lamT"] < 1.5*guide]
        print(f"C={Cname} {kr}: retrograde regular starts d in [{reg.min():.3f}, {reg.max():.3f}] ({len(reg)} pts)" if len(reg) else f"C={Cname} {kr}: none")
ax[0, 0].legend(fontsize=7, loc="lower right")
for a in ax[1]: a.set_xlabel("distance from planet along the $x$-axis")
for a in ax[:, 0]: a.set_ylabel(rf"$\lambda$ at $T$={T:.0f}")
ax[0, 1].text(rH*1.03, 5e-3, "Hill radius", fontsize=7, color="gray", rotation=90, va="bottom")
plt.tight_layout(); plt.savefig("fig_lyap_compare.png", dpi=200)
