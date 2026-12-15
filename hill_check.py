import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from cr3bp import rk45, jacobi
from dro import dro_ic, dro_for_C, mu

eps = mu ** (1/3)

def hill_rhs(t, s):
    X, Y, U, V = s
    r3 = (X*X + Y*Y) ** 1.5
    return [U, V, 2*V + 3*X - X/r3, -2*U - Y/r3]

def hill_C(s):
    X, Y, U, V = s
    return 3*X*X + 2/np.hypot(X, Y) - (U*U + V*V)

def to_hill(s):      # full CR3BP state -> Hill state (planet at origin, lengths in mu^(1/3))
    x, y, vx, vy = s
    return np.array([(x - (1 - mu))/eps, y/eps, vx/eps, vy/eps])

def to_full(h):
    return np.array([(1 - mu) + eps*h[0], eps*h[1], eps*h[2], eps*h[3]])

cases = {"C=3.00262": 3.00262, "C=2.992": 2.992}
fig, ax = plt.subplots(2, 2, figsize=(9, 6.5))
for j, (name, Ct) in enumerate(cases.items()):
    s0 = dro_ic(dro_for_C(Ct)); h0 = to_hill(s0)
    T = 60
    t = np.linspace(0, T, 6000)
    _, S = rk45(s0, T, rtol=1e-12, atol=1e-14, mu=mu, n_out=6000)
    H = solve_ivp(hill_rhs, (0, T), h0, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=t).y.T
    Hf = np.array([to_full(h) for h in H])
    sep = np.hypot(*(S[:, :2] - Hf[:, :2]).T) / eps          # separation in Hill units
    Cmap = 3 + mu**(2/3) * hill_C(h0)
    # period via downward... use time of 2nd upward y=0 crossing
    def period(Y, t):
        idx = np.where((Y[:-1] < 0) & (Y[1:] >= 0))[0]
        return t[idx[1]] - t[idx[0]] if len(idx) > 1 else np.nan
    Pf, Ph = period(S[:, 1], t), period(H[:, 1], t)
    print(f"{name}: full C={jacobi(s0, mu):.5f}; Hill-mapped C={Cmap:.5f}; "
          f"period full={Pf:.4f} Hill={Ph:.4f} (rel diff {abs(Pf-Ph)/Pf*100:.1f}%); "
          f"orbit extent full={np.hypot(S[:,0]-1+mu,S[:,1]).max()/eps:.3f} Hill={np.hypot(H[:,0],H[:,1]).max():.3f} (Hill units); "
          f"separation at t=10,30,60: {sep[np.searchsorted(t,10)]:.3f} {sep[np.searchsorted(t,30)]:.3f} {sep[-1]:.3f}")
    a = ax[0, j]; m = t <= 8
    a.plot((S[m, 0]-(1-mu))/eps, S[m, 1]/eps, "C0", label="full CR3BP")
    a.plot(H[m, 0], H[m, 1], "C3--", label="Hill")
    a.plot(0, 0, "o", color="C1", ms=4); a.set_aspect("equal")
    a.set_title(f"{name}: orbit (Hill units, first 8 time units)", fontsize=9)
    a.set_xlabel("$X$"); a.set_ylabel("$Y$"); a.legend(fontsize=7); a.grid(alpha=.25)
    b = ax[1, j]; b.semilogy(t, sep); b.set_xlabel("$t$"); b.set_ylabel("separation (Hill units)")
    b.set_title("Full vs Hill separation", fontsize=9); b.grid(alpha=.25)
plt.tight_layout(); plt.savefig("fig_hill_check.png", dpi=200)
