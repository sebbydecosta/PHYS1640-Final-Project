"""RK4 vs RK45 conservation of the Jacobi constant.  usage: python error_scaling_run.py {tadpole|chaotic}"""
import sys, math, numpy as np
from scipy.integrate import solve_ivp
from cr3bp import rhs, jacobi, rk4
from explore2 import ic

mu = 9.5e-4
T = 200.0
orbit = sys.argv[1]
r0 = {"tadpole": 1.03, "chaotic": 1.07}[orbit]
s0 = ic(r0, np.radians(60))
omu = 1.0 - mu

def f(x, y, vx, vy):
    r1 = math.hypot(x + mu, y); r2 = math.hypot(x - omu, y)
    a = omu/r1**3; b = mu/r2**3
    return vx, vy, 2*vy + x - a*(x+mu) - b*(x-omu), -2*vx + y - a*y - b*y

def C(x, y, vx, vy):
    return x*x + y*y + 2*omu/math.hypot(x+mu, y) + 2*mu/math.hypot(x-omu, y) - vx*vx - vy*vy

def rk4_fast(dt, n_samp=400):
    """Scalar-float RK4 (same scheme as cr3bp.rk4, ~10x faster). Returns max|dC| and dC(t) on a coarse grid."""
    x, y, vx, vy = map(float, s0); C0 = C(x, y, vx, vy)
    n = int(round(T/dt)); every = max(1, n//n_samp); mx = 0.0; ts, dcs = [], []
    h2, h6 = dt/2, dt/6
    for i in range(1, n+1):
        k1 = f(x, y, vx, vy)
        k2 = f(x+h2*k1[0], y+h2*k1[1], vx+h2*k1[2], vy+h2*k1[3])
        k3 = f(x+h2*k2[0], y+h2*k2[1], vx+h2*k2[2], vy+h2*k2[3])
        k4 = f(x+dt*k3[0], y+dt*k3[1], vx+dt*k3[2], vy+dt*k3[3])
        x += h6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y += h6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        vx += h6*(k1[2]+2*k2[2]+2*k3[2]+k4[2]); vy += h6*(k1[3]+2*k2[3]+2*k3[3]+k4[3])
        d = abs(C(x, y, vx, vy) - C0)
        if not d < 1e300: d = np.inf          # catches nan/overflow
        mx = max(mx, d)
        if i % every == 0: ts.append(i*dt); dcs.append(d)
    return mx, np.array(ts), np.array(dcs)

# consistency check against the library RK4 (short run)
dt_chk = 0.01
_, S = rk4(rhs, s0, 5.0, dt_chk, mu)
x, y, vx, vy = map(float, s0)
for _ in range(500):
    k1 = f(x, y, vx, vy); k2 = f(x+dt_chk/2*k1[0], y+dt_chk/2*k1[1], vx+dt_chk/2*k1[2], vy+dt_chk/2*k1[3])
    k3 = f(x+dt_chk/2*k2[0], y+dt_chk/2*k2[1], vx+dt_chk/2*k2[2], vy+dt_chk/2*k2[3])
    k4 = f(x+dt_chk*k3[0], y+dt_chk*k3[1], vx+dt_chk*k3[2], vy+dt_chk*k3[3])
    x += dt_chk/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y += dt_chk/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    vx += dt_chk/6*(k1[2]+2*k2[2]+2*k3[2]+k4[2]); vy += dt_chk/6*(k1[3]+2*k2[3]+2*k3[3]+k4[3])
print("fast vs library RK4, max state diff after 5 time units: %.1e" % np.abs(S[-1]-[x, y, vx, vy]).max())

dts = [0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625, 0.001953125]
out = {"dts": np.array(dts), "rk4_max": [], "rk4_cost": []}
for dt in dts:
    mx, ts, dcs = rk4_fast(dt)
    out["rk4_max"].append(mx); out["rk4_cost"].append(4*int(round(T/dt)))
    out[f"rk4_t_{dt}"] = ts; out[f"rk4_dc_{dt}"] = dcs
    print(f"{orbit} RK4 dt={dt:.5g}  max dC={mx:.3e}", flush=True)

rtols = [1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13]
out["rtols"] = np.array(rtols); out["rk45_max"] = []; out["rk45_cost"] = []
C0 = jacobi(s0, mu)
for rt in rtols:
    sol = solve_ivp(rhs, (0, T), s0, method="RK45", rtol=rt, atol=rt*1e-3, args=(mu,))
    Cs = np.array([jacobi(s, mu) for s in sol.y.T]); d = np.abs(Cs - C0)
    out["rk45_max"].append(d.max()); out["rk45_cost"].append(sol.nfev)
    if rt == 1e-9: out["rk45_t"] = sol.t; out["rk45_dc"] = d
    print(f"{orbit} RK45 rtol={rt:.0e}  max dC={d.max():.3e}  nfev={sol.nfev}  steps={len(sol.t)-1}", flush=True)
np.savez(f"errscale_{orbit}.npz", **{k: np.array(v) for k, v in out.items()})
