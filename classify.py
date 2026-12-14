"""Quantify exponential separation from existing Benettin runs and classify regular vs chaotic.
Discriminant: N = lambda(T)*T - lambda(T/2)*T/2 = e-folds of stretching accumulated in the SECOND half of a run.
  regular (linear separation):  N ~ ln 2 ~ 0.7 (plus O(1) libration wiggle)
  chaotic (exponential):        N ~ lambda_inf * T/2  >> 1
Rate of exponential separation: lambda_rate = N / (T/2) = 2*lambda(T) - lambda(T/2)."""
import glob, numpy as np, matplotlib, csv
matplotlib.use("Agg")
import matplotlib.pyplot as plt
YR = 11.862/(2*np.pi)              # years per rotating-frame time unit (Sun-Jupiter)
NREG, NCH = 3.0, 10.0               # N < 3 regular, N > 10 chaotic, else ambiguous (heuristic)
def cls(N): return "regular" if N < NREG else ("chaotic" if N > NCH else "ambiguous")
def pt(lT, lH, T):
    N = lT*T - lH*T/2; return N, N/(T/2)

# ---- named runs with full lambda(t) series
named = [("Tadpole r0=1.03", "lam_tadpole.npz", "tl"), ("Large tadpole r0=1.045 (T=2e4)", "lam_bigtadpole.npz", "tl"),
         ("Large tadpole r0=1.045 (T=2e5)", "bt_benettin.npz", "t"), ("Horseshoe r0=1.05", "lam_horseshoe.npz", "tl"),
         ("Scattering r0=1.07", "chaotic_1.07.npz", "tl"), ("DRO C=3.00262", "dro_lam_3.00262.npz", "tl"),
         ("DRO C=2.9998", "dro_lam_2.9998.npz", "tl"), ("DRO C=2.992", "dro_lam_2.992.npz", "tl")]
rows, series = [], {}
for lab, f, tk in named:
    D = np.load(f); t, lam = D[tk], D["lam"]; T = t[-1]; i2 = np.searchsorted(t, T/2) - 1
    N, rate = pt(lam[-1], lam[i2], T); series[lab] = (t, lam)
    rows.append([lab, T, lam[-1], rate, N, cls(N), "saved series"])
# runs B and D of horseshoe_long.py (T=2e4), read from the lambda(t) series it saves
for lab, f in [("r0=1.055 (horseshoe_long B)", "hslong_B.npz"), ("r0=1.05, theta=65 (horseshoe_long D)", "hslong_D.npz")]:
    D = np.load(f); t, lam = D["tl"], D["lam"]; T = t[-1]; i2 = np.searchsorted(t, T/2) - 1
    N, rate = pt(lam[-1], lam[i2], T); series[lab] = (t, lam)
    rows.append([lab, T, lam[-1], rate, N, cls(N), "saved series"])

# ---- bulk sets
groups = {}
for f in sorted(glob.glob("lyapmap_*.npz")):
    D = np.load(f); T = float(D["T"]); N = D["lamT"]*T - D["lamHalf"]*T/2
    groups.setdefault(r"fixed-$C$ scans ($T$=1500)", []).extend(N.tolist())
for f, g in [("longruns_all.npy", r"reruns of ambiguous ($T$=$10^4$)"), ("spot_check.npy", r"spot-checks of 'regular' ($T$=$10^4$)")]:
    R = np.load(f); N = R[:, 7]*1e4 - R[:, 6]*5e3; groups[g] = N.tolist()
groups["named orbits (this table)"] = [r[4] for r in rows]

# ---- table
print(f"{'run':40s} {'T':>7s} {'lam(T)':>8s} {'lam_rate':>9s} {'N':>7s}  class      t_L[yr]  horizon 1e-6->1 [yr]")
with open("lyapunov_classification.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["run", "T", "lambda_T", "lambda_rate", "N_second_half", "class", "t_L_time_units", "t_L_years", "horizon_years", "source"])
    for lab, T, lT, rate, N, c, src in rows:
        tL = 1/rate if c == "chaotic" else np.nan; hz = np.log(1e6)*tL
        print(f"{lab:40s} {T:7.0f} {lT:8.5f} {rate:9.2e} {N:7.1f}  {c:9s}  {tL*YR:7.0f}  {hz*YR:8.0f}" if c == "chaotic" else
              f"{lab:40s} {T:7.0f} {lT:8.5f} {rate:9.2e} {N:7.1f}  {c:9s}      -        -")
        w.writerow([lab, T, lT, rate, N, c, tL, tL*YR, hz*YR, src])
for g, N in groups.items():
    N = np.array(N); print(f"{g}: n={len(N)}  regular={np.sum(N<NREG)}  ambiguous={np.sum((N>=NREG)&(N<=NCH))}  chaotic={np.sum(N>NCH)}")

# ---- figure
fig, ax = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1.1, 1]})
rng = np.random.default_rng(0)
for k, (g, N) in enumerate(groups.items()):
    N = np.clip(np.array(N), 0.1, None)
    col = np.where(N < NREG, "C0", np.where(N > NCH, "C3", "C1"))
    ax[0].scatter(N, k + rng.uniform(-.18, .18, len(N)), s=12, c=col, alpha=.75, edgecolors="none")
ax[0].axvspan(0.1, NREG, color="C0", alpha=.08); ax[0].axvspan(NCH, 3e3, color="C3", alpha=.08)
ax[0].axvline(np.log(2), color="C0", ls="--", lw=.8); ax[0].text(np.log(2)*1.05, len(groups)-.55, r"$\ln 2$", fontsize=7, color="C0")
ax[0].set_xscale("log"); ax[0].set_xlim(0.1, 3e3); ax[0].set_ylim(-0.6, len(groups) - 0.35); ax[0].set_yticks(range(len(groups))); ax[0].set_yticklabels(list(groups), fontsize=7)
ax[0].set_xlabel(r"$N = \lambda(T)\,T - \lambda(T/2)\,T/2$  (e-folds gained in second half of run)")
ax[0].set_title("(a) Exponential-growth discriminant (values < 0.1 shown at 0.1)", fontsize=9)
ax[0].text(0.12, -.45, "regular", color="C0", fontsize=8); ax[0].text(NCH*1.1, -.45, "chaotic", color="C3", fontsize=8)
ax[0].grid(alpha=.25, axis="x", which="both")
show = ["Tadpole r0=1.03", "DRO C=3.00262", "Large tadpole r0=1.045 (T=2e5)", "Horseshoe r0=1.05", "Scattering r0=1.07"]
for lab, c in zip(show, ["C0", "C9", "C2", "C1", "C3"]):
    t, lam = series[lab]; S = lam*t - np.log(t)
    ax[1].semilogx(t, S, color=c, lw=.9, label=lab)
ax[1].set_yscale("symlog", linthresh=10); ax[1].axhline(0, color="k", lw=.6)
ax[1].set_xlabel("$t$"); ax[1].set_ylabel(r"excess stretching $\lambda t - \ln t$")
ax[1].set_title("(b) Linear separation stays flat; exponential separation grows as $\\lambda_\\infty t$", fontsize=9)
ax[1].legend(fontsize=7, loc="upper left"); ax[1].grid(alpha=.25, which="both")
plt.tight_layout(); plt.savefig("fig_lyapunov_classification.png", dpi=200)
