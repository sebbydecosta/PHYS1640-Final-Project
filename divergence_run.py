"""Divergence of nearby trajectories, Delta r(t), for one orbit.
usage: python divergence_run.py {tadpole|bigtadpole|horseshoe|chaotic}
Integrates a reference orbit plus 4 neighbours offset by |dr0| = 1e-6 in position
(directions 0, 90, 180, 270 deg), all together with DOP853. Repeats the reference and
the 0-deg neighbour at a 10x tighter tolerance as a numerical-convergence check."""
import sys, time, numpy as np
from scipy.integrate import solve_ivp
from explore2 import ic

mu = 9.5e-4; T = 10000; dr0 = 1e-6
cases = {"tadpole": 1.03, "bigtadpole": 1.045, "horseshoe": 1.05, "chaotic": 1.07}
name = sys.argv[1] if __name__ == "__main__" else None
if name: s0 = ic(cases[name], np.radians(60))

def rhs_multi(t, S):
    S = S.reshape(-1, 4); x, y, vx, vy = S.T
    r1 = np.hypot(x + mu, y); r2 = np.hypot(x - 1 + mu, y)
    ax = 2*vy + x - (1-mu)*(x+mu)/r1**3 - mu*(x-1+mu)/r2**3
    ay = -2*vx + y - (1-mu)*y/r1**3 - mu*y/r2**3
    return np.column_stack([vx, vy, ax, ay]).ravel()

def run(states, rtol, atol, n_out=20001):
    te = np.linspace(0, T, n_out)
    sol = solve_ivp(rhs_multi, (0, T), np.ravel(states), method="DOP853", rtol=rtol, atol=atol, t_eval=te)
    return sol.t, sol.y.reshape(len(states), 4, -1)

if __name__ == "__main__":
    angles = np.radians([0, 90, 180, 270])
    states = [s0] + [s0 + np.array([dr0*np.cos(a), dr0*np.sin(a), 0, 0]) for a in angles]
    t0 = time.time()
    t, Y = run(states, 1e-12, 1e-14)
    dr = np.array([np.hypot(Y[k, 0] - Y[0, 0], Y[k, 1] - Y[0, 1]) for k in range(1, 5)])
    _, Yc = run(states[:2], 1e-13, 1e-15)
    dr_chk = np.hypot(Yc[1, 0] - Yc[0, 0], Yc[1, 1] - Yc[0, 1])
    pre = dr[0] < 1e-2                                   # compare only before saturation
    reldiff = np.max(np.abs(dr_chk[pre] - dr[0][pre]) / dr[0][pre][...]) if pre.any() else np.nan
    mind = np.hypot(Y[0, 0] - 1 + mu, Y[0, 1]).min()
    np.savez(f"div_{name}.npz", t=t, dr=dr, dr_chk=dr_chk, r0=cases[name], mind=mind)
    print(f"{name}: r0={cases[name]}  final dr (4 dirs) = {np.round(dr[:, -1], 4).tolist()}  "
          f"tol check: max rel diff before dr=1e-2: {reldiff:.1e}  min planet dist={mind:.4f}  {time.time()-t0:.0f}s")
