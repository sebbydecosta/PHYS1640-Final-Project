import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from cr3bp import rhs, jacobi

def hill_rhs(t, s):
    X, Y, U, V = s; r3 = (X*X+Y*Y)**1.5
    return [U, V, 2*V+3*X-X/r3, -2*U-Y/r3]

def vx_return(f, s0, args=()):
    ev = lambda t, s, *a: s[1]
    ev.terminal = True; ev.direction = 1
    sol = solve_ivp(f, (0, 40), s0, method="DOP853", rtol=1e-12, atol=1e-14, events=ev, args=args)
    if not len(sol.t_events[0]): return np.nan, np.nan, np.nan
    return sol.y_events[0][0][2], sol.t_events[0][0], sol

def find_dro(make_state, lo, hi, f, args=()):
    vs = np.linspace(lo, hi, 60)
    g = np.array([vx_return(f, make_state(v), args)[0] for v in vs])
    for i in np.where(np.sign(g[:-1])*np.sign(g[1:]) < 0)[0]:
        v = brentq(lambda v: vx_return(f, make_state(v), args)[0], vs[i], vs[i+1], xtol=1e-14)
        return v
    return None

def metrics_hill(X0):
    mk = lambda V: [X0, 0, 0, V]
    V = find_dro(mk, -4, -0.3, lambda t, s: hill_rhs(t, s))
    _, th, _ = vx_return(lambda t, s: hill_rhs(t, s), mk(V))
    T = 2*th
    sol = solve_ivp(lambda t, s: hill_rhs(t, s), (0, T), mk(V), method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    tt = np.linspace(0, T, 4000); Y = sol.sol(tt)
    C = 3*X0**2 + 2/X0 - V**2
    return T, np.hypot(Y[0], Y[1]).max(), C

def metrics_full(mu, X0):
    eps = mu**(1/3); x0 = 1 - mu + eps*X0
    mk = lambda V: [x0, 0, 0, eps*V]
    V = find_dro(mk, -4, -0.3, rhs, (mu,))
    _, th, _ = vx_return(rhs, mk(V), (mu,))
    T = 2*th
    sol = solve_ivp(rhs, (0, T), mk(V), method="DOP853", rtol=1e-12, atol=1e-14, args=(mu,), dense_output=True)
    tt = np.linspace(0, T, 4000); Y = sol.sol(tt)
    ext = np.hypot(Y[0]-(1-mu), Y[1]).max()/eps
    Chat = (jacobi(mk(V), mu) - 3)/mu**(2/3)
    return T, ext, Chat

mus = [1e-6, 1e-5, 1e-4, 9.5e-4, 1.215e-2, 5e-2]
X0s = [0.3, 0.55, 1.1]
res = {}
for X0 in X0s:
    Th, Eh, Ch = metrics_hill(X0)
    print(f"X0={X0}: Hill period={Th:.4f} extent={Eh:.4f} C_H={Ch:.4f}")
    rows = []
    for mu in mus:
        try:
            T, E, Chat = metrics_full(mu, X0)
            rows.append((mu, abs(T-Th)/Th, abs(E-Eh)/Eh, abs(Chat-Ch)/abs(Ch)))
            print(f"   mu={mu:.3g}: period {T:.4f} ({abs(T-Th)/Th*100:.2f}%), extent {E:.4f} ({abs(E-Eh)/Eh*100:.2f}%), C^ {Chat:.4f} ({abs(Chat-Ch)/abs(Ch)*100:.2f}%)")
        except Exception as ex:
            print(f"   mu={mu:.3g}: failed ({ex})"); rows.append((mu, np.nan, np.nan, np.nan))
    res[X0] = np.array(rows)

fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
for X0, R in res.items():
    ax[0].loglog(R[:, 0], R[:, 1]*100, "o-", label=f"$X_0$={X0}")
    ax[1].loglog(R[:, 0], R[:, 3]*100, "o-", label=f"$X_0$={X0}")
mm = np.array([1e-6, 1e-1])
for a in ax:
    a.loglog(mm, 100*mm**(1/3)*0.3, "k--", lw=.8, label=r"$\propto\mu^{1/3}$"); a.axvline(9.5e-4, color="gray", ls=":", lw=.8); a.axvline(1.215e-2, color="gray", ls=":", lw=.8)
    a.set_xlabel(r"$\mu$"); a.grid(alpha=.25, which="both"); a.legend(fontsize=7)
ax[0].set_ylabel("period error vs Hill (%)"); ax[1].set_ylabel(r"error in scaled $(C-3)/\mu^{2/3}$ (%)")
ax[0].set_title("DRO period: full CR3BP vs Hill", fontsize=9); ax[1].set_title("Scaled Jacobi constant", fontsize=9)
plt.tight_layout(); plt.savefig("fig_hill_scaling.png", dpi=200)
