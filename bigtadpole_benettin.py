"""Benettin lambda for the large tadpole out to T=200000 (renormalized every 10 time units,
so the separation stays in the linear regime). Tests whether the late super-linear growth
of Delta r is slow chaos (lambda plateaus) or a finite-amplitude effect (lambda keeps falling ~1/T)."""
import numpy as np, time
from scipy.integrate import solve_ivp
from divergence_run import rhs_multi, mu
from explore2 import ic
T, R, d0 = 200000, 10.0, 1e-6
a = ic(1.045, np.radians(60)); b = a + np.array([d0, 0, 0, 0])
acc, out, t0 = 0.0, [], time.time()
for k in range(int(T/R)):
    y = solve_ivp(rhs_multi, (0, R), np.concatenate([a, b]), method="DOP853", rtol=1e-12, atol=1e-14).y[:, -1]
    a, b = y[:4], y[4:]; d = np.linalg.norm(b - a); acc += np.log(d/d0); b = a + (b - a)*d0/d
    out.append(acc/((k+1)*R))
    if (k+1) % 2000 == 0: print(f"t={(k+1)*R:.0f}  lambda={out[-1]:.6f}  lambda*t={out[-1]*(k+1)*R:.1f}  {time.time()-t0:.0f}s", flush=True)
np.savez("bt_benettin.npz", t=R*np.arange(1, len(out)+1), lam=np.array(out))
