"""
cr3bp.py -- starter code: planar circular restricted three-body problem (CR3BP).

Dimensionless rotating frame: primaries m1 = 1-mu at (-mu, 0), m2 = mu at (1-mu, 0).
State s = [x, y, vx, vy].
"""
import numpy as np
from scipy.integrate import solve_ivp

MU = 0.01215  # Earth-Moon; try 9.5e-4 (Sun-Jupiter) for Trojan/tadpole orbits


def rhs(t, s, mu=MU):
    x, y, vx, vy = s
    r1 = np.hypot(x + mu, y)
    r2 = np.hypot(x - 1 + mu, y)
    ax = 2*vy + x - (1-mu)*(x+mu)/r1**3 - mu*(x-1+mu)/r2**3
    ay = -2*vx + y - (1-mu)*y/r1**3 - mu*y/r2**3
    return np.array([vx, vy, ax, ay])


def jacobi(s, mu=MU):
    """C = 2*Omega - v^2, Omega = (x^2+y^2)/2 + (1-mu)/r1 + mu/r2 (conserved)."""
    x, y, vx, vy = s
    r1 = np.hypot(x + mu, y)
    r2 = np.hypot(x - 1 + mu, y)
    return x**2 + y**2 + 2*(1-mu)/r1 + 2*mu/r2 - (vx**2 + vy**2)


def rk4(f, s0, t_end, dt, mu=MU):
    """Fixed-step RK4. Returns t array and states (N, 4)."""
    n = int(round(t_end/dt))
    t = np.linspace(0, n*dt, n+1)
    S = np.empty((n+1, 4))
    S[0] = s0
    for i in range(n):
        s = S[i]
        k1 = f(t[i], s, mu)
        k2 = f(t[i]+dt/2, s+dt*k1/2, mu)
        k3 = f(t[i]+dt/2, s+dt*k2/2, mu)
        k4 = f(t[i]+dt, s+dt*k3, mu)
        S[i+1] = s + dt*(k1+2*k2+2*k3+k4)/6
    return t, S


def rk45(s0, t_end, rtol=1e-9, atol=1e-12, mu=MU, n_out=2000):
    """Adaptive Dormand-Prince via SciPy (the 'RK45' method)."""
    te = np.linspace(0, t_end, n_out)
    sol = solve_ivp(rhs, (0, t_end), s0, method="RK45", t_eval=te,
                    rtol=rtol, atol=atol, args=(mu,))
    return sol.t, sol.y.T


def delta_C(S, mu=MU):
    C = np.array([jacobi(s, mu) for s in S])
    return np.abs(C - C[0])


def lyapunov(s0, t_end, d0=1e-6, mu=MU, renorm_dt=0.5):
    """Benettin two-trajectory estimate with periodic renormalisation (position+velocity distance).
    Returns (t, running lambda_estimate)."""
    s_a = np.array(s0, float)
    s_b = s_a + np.array([d0, 0, 0, 0])
    log_sum, t, ts, lam = 0.0, 0.0, [], []
    while t < t_end - 1e-12:
        sol = solve_ivp(rhs, (0, renorm_dt), np.concatenate([s_a, s_b])[:4], method="DOP853",
                        rtol=1e-11, atol=1e-13, args=(mu,))
        a = sol.y[:, -1]
        sol_b = solve_ivp(rhs, (0, renorm_dt), s_b, method="DOP853",
                          rtol=1e-11, atol=1e-13, args=(mu,))
        b = sol_b.y[:, -1]
        d = np.linalg.norm(b - a)
        log_sum += np.log(d/d0)
        s_a = a
        s_b = a + (b - a)*d0/d
        t += renorm_dt
        ts.append(t)
        lam.append(log_sum/t)
    return np.array(ts), np.array(lam)


if __name__ == "__main__":
    # Quick sanity check: Jacobi drift vs step size for one orbit
    s0 = np.array([0.8, 0.0, 0.0, 0.5])
    print("C(0) =", jacobi(s0))
    for dt in [1e-2, 5e-3, 2.5e-3, 1.25e-3]:
        t, S = rk4(rhs, s0, 10.0, dt)
        print(f"RK4 dt={dt:.5g}  max dC = {delta_C(S).max():.3e}")
    t, S = rk45(s0, 10.0)
    print(f"RK45 rtol=1e-9 max dC = {delta_C(S).max():.3e}")
