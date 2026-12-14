"""Chaos-threshold figure: coarse overview (scan_coarse.npz, T=3000) plus zooms of the two
transition windows (scan_fine_in.npz, scan_fine_out.npz, T=10000)."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cr3bp import jacobi
from explore2 import ic
mu = 9.5e-4; rH = (mu/3)**(1/3); NREG, NCH = 3.0, 10.0
cols = {"tadpole": "C0", "horseshoe": "C1", "close encounter": "C3"}

def load(tag):
    if not os.path.exists(f"scan_{tag}.npz"): return None
    R = np.load(f"scan_{tag}.npz")["rows"]; R = R[np.lexsort((R[:, 1], R[:, 0]))]
    d = dict(zip(["r0", "th", "T", "lam", "lamh", "N", "azmax", "azmin", "mind"], R.T))
    d["rate"] = d["N"]/(d["T"]/2)
    d["typ"] = np.where(d["mind"] < rH, "close encounter", np.where(d["azmax"] >= 175, "horseshoe", "tadpole"))
    d["ur"] = np.unique(d["r0"]); d["med"] = np.array([np.median(d["N"][d["r0"] == u]) for u in d["ur"]])
    return d

def panel_N(a, d, title):
    lo = [d["N"][d["r0"] == u].min() for u in d["ur"]]; hi = [d["N"][d["r0"] == u].max() for u in d["ur"]]
    a.fill_between(d["ur"], np.clip(lo, .1, None), np.clip(hi, .1, None), color="gray", alpha=.2, lw=0)
    a.semilogy(d["ur"], np.clip(d["med"], .1, None), "k-", lw=.7)
    for k, c in cols.items():
        m = d["typ"] == k
        if m.any(): a.scatter(d["r0"][m], np.clip(d["N"][m], .1, None), s=9, c=c, edgecolors="none", zorder=3, label=k)
    a.axhspan(.1, NREG, color="C0", alpha=.06); a.axhspan(NCH, 1e4, color="C3", alpha=.06)
    a.axhline(np.log(2), color="C0", ls="--", lw=.7)
    a.set_ylim(.1, 1e4 if d["T"][0] > 5000 else 3e3); a.grid(alpha=.25, which="both"); a.set_title(title, fontsize=9)

def threshold_summary(d, side):
    """r0 values where the ensemble median first exceeds NCH (moving away from the regular core) and the first close encounter."""
    ur = d["ur"]; order = ur.argsort() if side == "out" else ur.argsort()[::-1]
    first_ch = next((ur[i] for i in order if d["med"][list(ur).index(ur[i])] > NCH), None)
    enc = [u for u in ur[order] if (d["typ"][d["r0"] == u] == "close encounter").any()]
    hs = [u for u in ur[order] if (d["typ"][d["r0"] == u] == "horseshoe").any()]
    return first_ch, (hs[0] if hs else None), (enc[0] if enc else None)

C = load("coarse"); FI = load("fine_in"); FO = load("fine_out")
fig = plt.figure(figsize=(10, 10))
gs = fig.add_gridspec(4, 2, height_ratios=[1.2, .6, 1, .8], hspace=.45, wspace=.18)
a = fig.add_subplot(gs[0, :]); panel_N(a, C, rf"(a) Overview: starts at $\theta_0$ = 59°, 60°, 61° on a circular orbit of radius $r_0$ ($T$ = {C['T'][0]:.0f})")
for F in (FI, FO):
    if F is not None: a.axvspan(F["ur"].min(), F["ur"].max(), color="k", alpha=.06)
a.set_ylabel(r"$N=\lambda(T)T-\lambda(T/2)T/2$"); a.legend(fontsize=7, loc="upper center", ncol=3)
b = fig.add_subplot(gs[1, :], sharex=a)
for u in C["ur"]:
    m = C["r0"] == u; b.vlines(u, C["azmin"][m].min(), C["azmax"][m].max(), color="gray", lw=1.4, alpha=.6)
for y, s in [(0, "planet"), (60, "L4"), (180, "L3")]: b.axhline(y, color="k", ls=":", lw=.6); b.text(C["ur"][0] - .002, y + 4, s, fontsize=7)
b.set_ylim(-5, 195); b.set_ylabel("|azimuth| range (°)"); b.set_xlabel(r"$r_0$"); b.grid(alpha=.25)
b.set_title("(b) Angular range covered by each orbit", fontsize=9)
for j, (F, name) in enumerate([(FI, "inner"), (FO, "outer")]):
    if F is None: continue
    a = fig.add_subplot(gs[2, j]); panel_N(a, F, f"({'cd'[j]}) {name} transition, $T$ = {F['T'][0]:.0f}")
    if j == 0: a.set_ylabel(r"$N$")
    r = fig.add_subplot(gs[3, j], sharex=a)
    for k, c in cols.items():
        m = F["typ"] == k
        if m.any(): r.scatter(F["r0"][m], F["rate"][m], s=9, c=c, edgecolors="none")
    r.axhline(0, color="k", lw=.6); r.grid(alpha=.25); r.set_xlabel(r"$r_0$")
    if j == 0: r.set_ylabel(r"separation rate $N/(T/2)$")
plt.savefig("fig_threshold.png", dpi=200, bbox_inches="tight")

print(f"coarse: {len(C['r0'])} runs" + (f"; fine_in: {len(FI['r0'])}" if FI is not None else "") + (f"; fine_out: {len(FO['r0'])}" if FO is not None else ""))
for F, side, name in [(FI, "in", "inner"), (FO, "out", "outer")]:
    if F is None: continue
    fc, hs, enc = threshold_summary(F, side)
    Cv = lambda r: jacobi(ic(r, np.radians(60)), mu) if r is not None else np.nan
    print(f"{name}: first horseshoe r0={hs} (C={Cv(hs):.5f}); first median N>{NCH:.0f} r0={fc} (C={Cv(fc):.5f}); first close encounter r0={enc} (C={Cv(enc):.5f})")
    for u in F["ur"]:
        m = F["r0"] == u
        print(f"  r0={u:.4f}  N=" + ",".join(f"{x:7.1f}" for x in F["N"][m]) + "  types=" + ",".join(t[0].upper() for t in F["typ"][m]))
