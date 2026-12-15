import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from cr3bp import rhs, jacobi
mu = 9.5e-4

def half_cross(vy, x0, side):
    """integrate from (x0,0,0,vy); return vx at next downward-or-upward y=0 crossing (after leaving)."""
    ev = lambda t, s, mu: s[1]
    ev.terminal = False; ev.direction = 0
    s0 = [x0, 0, 0, vy]
    sol = solve_ivp(rhs, (0, 60), s0, method="DOP853", rtol=1e-12, atol=1e-14,
                    events=ev, args=(mu,), dense_output=False)
    te, ys = sol.t_events[0], sol.y_events[0]
    # skip t~0 crossing
    for t, y in zip(te, ys):
        if t > 0.05:
            return t, y
    return None, None

if __name__=="__main__":
    out = []
    for d in [0.05, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5]:
        x0 = 1 - mu + d
        # scan vy (retrograde = negative at x>planet) for a sign change of vx at crossing
        vys = np.linspace(-1.5, -0.01, 60); vals = []
        for vy in vys:
            t, y = half_cross(vy, x0, 1)
            vals.append(np.nan if y is None else y[2])
        vals = np.array(vals); sc = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
        sols = []
        for i in sc:
            try:
                f = lambda vy: half_cross(vy, x0, 1)[1][2]
                vy = brentq(f, vys[i], vys[i+1], xtol=1e-13)
                t, y = half_cross(vy, x0, 1)
                sols.append((vy, 2*t, jacobi([x0, 0, 0, vy], mu), y[0]))
            except Exception as e:
                pass
        print(f"d={d}: ", [(f"vy={s[0]:.4f}", f"P={s[1]:.2f}", f"C={s[2]:.5f}", f"xcross={s[3]:.3f}") for s in sols])
    
