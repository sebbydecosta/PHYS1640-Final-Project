import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from cr3bp import rhs, jacobi
mu = 9.5e-4

def vx_at_return(vy, x0):
    ev = lambda t, s, mu: s[1]
    ev.terminal = True; ev.direction = 1          # y crosses zero upward (after going below)
    sol = solve_ivp(rhs, (0, 15), [x0, 0, 0, vy], method="DOP853", rtol=1e-12, atol=1e-14,
                    events=ev, args=(mu,))
    return sol.y_events[0][0][2] if len(sol.t_events[0]) else np.nan

def dro_ic(d, lo=-0.30, hi=-0.12):
    """Symmetric retrograde loop about the planet: start (1-mu+d, 0, 0, vy)."""
    x0 = 1 - mu + d
    vys = np.linspace(lo, hi, 15)
    v = np.array([vx_at_return(a, x0) for a in vys])
    for i in np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]:
        vy = brentq(vx_at_return, vys[i], vys[i+1], args=(x0,), xtol=1e-14)
        return np.array([x0, 0, 0, vy])
    raise RuntimeError("no DRO found")

def dro_for_C(Ct):
    return brentq(lambda d: jacobi(dro_ic(d), mu) - Ct, 0.03, 0.11, xtol=1e-11)

if __name__ == "__main__":
    for Ct in [3.00262, 2.9998, 2.992]:
        d = dro_for_C(Ct); s0 = dro_ic(d)
        print(f"C target {Ct}: d={d:.6f} s0={s0.tolist()} C={jacobi(s0, mu):.6f}")
