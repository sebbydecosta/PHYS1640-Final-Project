import numpy as np
from scipy.integrate import solve_ivp
from cr3bp import rhs, jacobi

mu = 9.5e-4

def rhs2(t, s, mu):
    return np.concatenate([rhs(t, s[:4], mu), rhs(t, s[4:], mu)])

def lam_traj(s0, T, d0=1e-6, renorm_dt=1.0, mu=mu, rtol=1e-10, atol=1e-12):
    """Benettin estimate; both trajectories integrated together. Returns running lambda at the end of each interval and min planet distance."""
    a = np.array(s0, float); b = a + np.array([d0, 0, 0, 0])
    acc, t, mind = 0.0, 0.0, np.inf
    lam_end = []
    n = int(round(T/renorm_dt))
    for k in range(n):
        sol = solve_ivp(rhs2, (0, renorm_dt), np.concatenate([a, b]), method="DOP853",
                        rtol=rtol, atol=atol, args=(mu,))
        if sol.status != 0: break
        y = sol.y
        mind = min(mind, np.hypot(y[0]-1+mu, y[1]).min())
        a, b = y[:4, -1], y[4:, -1]
        d = np.linalg.norm(b - a)
        acc += np.log(d/d0); b = a + (b - a)*d0/d
        lam_end.append(acc/((k+1)*renorm_dt))
    return np.array(lam_end), mind

def ic_axis(x0, sign, C, mu=mu):
    v2 = x0**2 + 2*(1-mu)/abs(x0+mu) + 2*mu/abs(x0-1+mu) - C
    return None if v2 < 0 else np.array([x0, 0.0, 0.0, sign*np.sqrt(v2)])
