"""Extend the large-tadpole divergence run (r0=1.045) in segments so long runs fit in short jobs.
usage: python bigtadpole_long.py <segment_index>   (segment k covers t in [k*SEG, (k+1)*SEG])"""
import sys, time, numpy as np
from scipy.integrate import solve_ivp
from divergence_run import rhs_multi, mu, dr0
from explore2 import ic
SEG = 25000; k = int(sys.argv[1])
if k == 0:
    s0 = ic(1.045, np.radians(60))
    ang = np.radians([0, 90, 180, 270])
    S = np.concatenate([s0] + [s0 + np.array([dr0*np.cos(a), dr0*np.sin(a), 0, 0]) for a in ang])
else:
    S = np.load(f"bt_seg{k-1}.npz")["final"]
t0 = time.time()
te = np.linspace(k*SEG, (k+1)*SEG, 50001)
sol = solve_ivp(rhs_multi, (k*SEG, (k+1)*SEG), S, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=te)
Y = sol.y.reshape(5, 4, -1)
dr = np.array([np.hypot(Y[j, 0] - Y[0, 0], Y[j, 1] - Y[0, 1]) for j in range(1, 5)])
np.savez(f"bt_seg{k}.npz", t=sol.t, dr=dr, final=sol.y[:, -1])
print(f"segment {k}: t=[{k*SEG},{(k+1)*SEG}] status={sol.status} log-mean dr at end={np.exp(np.log(dr[:, -1]).mean()):.3e} {time.time()-t0:.0f}s")
