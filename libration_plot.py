import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cr3bp import rk45
from explore2 import ic

mu = 9.5e-4; T = 2000
runs = {
    "A: r=1.050, θ=60° (horseshoe, near separatrix)": (1.050, 60, "C0"),
    "B: r=1.055, θ=60° (chaotic)": (1.055, 60, "C1"),
    "C: r=1.045, θ=60° (large tadpole)": (1.045, 60, "C2"),
    "D: r=1.050, θ=65° (chaotic)": (1.050, 65, "C3"),
}
fig, axs = plt.subplots(4, 1, figsize=(9, 7), sharex=True)
for ax, (lab, (r, th, col)) in zip(axs, runs.items()):
    s0 = ic(r, np.radians(th))
    t, S = rk45(s0, T, rtol=1e-11, atol=1e-13, mu=mu, n_out=20000)
    ang = np.degrees(np.arctan2(S[:, 1], S[:, 0]))      # 0 deg = planet, 180 deg = L3
    ang[1:][np.abs(np.diff(ang)) > 180] = np.nan         # break line at +/-180 wrap
    ax.plot(t, ang, color=col, lw=1)
    for y, name in [(60, "L4"), (180, "L3"), (-60, "L5")]:
        ax.axhline(y, color="k", lw=.5, ls=":", alpha=.5)
    ax.set_ylim(-190, 190); ax.set_yticks([-180, -60, 0, 60, 180])
    ax.set_ylabel("azimuth (°)"); ax.set_title(lab, fontsize=9, loc="left", pad=2)
    ax.grid(alpha=.2)
axs[-1].set_xlabel("$t$ (rotating-frame time units)")
fig.suptitle("Azimuthal libration about the barycenter (0° = planet, ±180° = L3, dotted = L4, L5)", fontsize=10)
plt.tight_layout(rect=[0, 0, 1, .97]); plt.savefig("fig_libration.png", dpi=200)
