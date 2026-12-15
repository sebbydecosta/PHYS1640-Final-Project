import glob, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
segs = sorted(glob.glob("bt_seg*.npz"), key=lambda f: int(f[6:-4]))
t = np.concatenate([np.load(f)["t"][(1 if i else 0):] for i, f in enumerate(segs)])
dr = np.concatenate([np.load(f)["dr"][:, (1 if i else 0):] for i, f in enumerate(segs)], axis=1)
L = np.log(dr).mean(axis=0)                         # log-mean over the 4 offset directions

# libration period from the dominant low frequency of log dr
dt = t[1] - t[0]; m = t > 2000
spec = np.abs(np.fft.rfft(L[m] - L[m].mean())); f = np.fft.rfftfreq(m.sum(), dt)
sel = (f > 1/5000) & (f < 1/200); P = 1/f[sel][np.argmax(spec[sel])]

# libration-averaged envelope: mean of log dr over windows of 3 periods
W = int(round(3*P/dt)); nb = len(t)//W
tb = t[:nb*W].reshape(nb, W).mean(1); Lb = L[:nb*W].reshape(nb, W).mean(1)
keep = tb > 3*P
tb, Lb = tb[keep], Lb[keep]

# local slope d log<dr> / d log t from successive pairs of window means spaced x2 in time
def local_slopes(tb, Lb):
    out = []
    for i in range(len(tb)):
        j = np.searchsorted(tb, 2*tb[i])
        if j < len(tb): out.append((np.sqrt(tb[i]*tb[j]), (Lb[j]-Lb[i])/np.log(tb[j]/tb[i])))
    return np.array(out)
S = local_slopes(tb, Lb)

# fits: early (t<1e4, the earlier window) and late (t>2e4)
def fit(lo, hi):
    w = (tb >= lo) & (tb <= hi); p, b = np.polyfit(np.log(tb[w]), Lb[w], 1); return p, b, w.sum()
p_all, b_all, n_all = fit(3*P, t[-1])
p_late, b_late, n_late = fit(2e4, t[-1])
p_early, b_early, n_early = fit(3*P, 1e4)
print(f"T={t[-1]:.0f}, libration period P={P:.0f}, window=3P, {len(tb)} window means")
print(f"power-law exponent: t<1e4: {p_early:.2f} ({n_early} pts) | t>2e4: {p_late:.2f} ({n_late} pts) | all: {p_all:.2f}")
print("local slope at t~", [(int(a), round(b, 2)) for a, b in S[::max(1, len(S)//10)]])
print("final log-mean dr:", f"{np.exp(L[-1]):.3e}")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [1.6, 1]})
step = max(1, len(t)//60000)
ax[0].loglog(t[1::step], np.exp(L[1::step]), color="C1", lw=.3, alpha=.5, label=r"$\langle\Delta r\rangle$ (log-mean, 4 directions)")
ax[0].loglog(tb, np.exp(Lb), "o", color="C0", ms=3, label=f"averaged over 3 libration periods ($P\\approx${P:.0f})")
tt = np.array([tb[0], t[-1]])
ax[0].loglog(tt, np.exp(b_late)*tt**p_late, "k--", lw=1.2, label=rf"fit $t>2\times10^4$: $\propto t^{{{p_late:.2f}}}$")
ax[0].loglog(tt, np.exp(b_late)*tt**1.0 * (tb[-1]**p_late/tb[-1]**1.0), "k:", lw=1, label=r"$\propto t$ (reference)")
ax[0].axvline(1e4, color="gray", ls=":", lw=.8); ax[0].text(1.05e4, 2e-6, "previous run\nended here", fontsize=7, color="gray")
ax[0].set_xlabel("$t$"); ax[0].set_ylabel(r"$\Delta r(t)$"); ax[0].legend(fontsize=7, loc="upper left"); ax[0].grid(alpha=.25, which="both")
ax[0].set_title("Large tadpole ($r_0$=1.045): separation of nearby trajectories", fontsize=9)
ax[1].semilogx(S[:, 0], S[:, 1], "o-", ms=3, color="C0")
ax[1].axhline(1, color="k", ls=":", lw=1, label="linear shear ($p$=1)")
ax[1].axhline(p_late, color="k", ls="--", lw=1, label=f"late-time fit ($p$={p_late:.2f})")
ax[1].set_xlabel("$t$"); ax[1].set_ylabel(r"local exponent $d\ln\langle\Delta r\rangle/d\ln t$")
ax[1].set_ylim(0, 2); ax[1].legend(fontsize=7); ax[1].grid(alpha=.25, which="both")
ax[1].set_title("Local power-law exponent", fontsize=9)
plt.tight_layout(); plt.savefig("fig_bigtadpole_long.png", dpi=200)
