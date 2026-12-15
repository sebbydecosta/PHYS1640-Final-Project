"""Large-tadpole Benettin run to T=200000 with a chosen tolerance and initial offset.
usage: python bt_benettin_variant.py <rtol> <d0> <tag>   (atol = rtol/100; renormalize every 10)"""
import sys, time, numpy as np
from scipy.integrate import solve_ivp
from divergence_run import rhs_multi
from explore2 import ic
rtol, d0, tag = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
T, R = 200000, 10.0
a = ic(1.045, np.radians(60)); b = a + np.array([d0, 0, 0, 0])
acc, out, t0 = 0.0, [], time.time()
for k in range(int(T/R)):
    y = solve_ivp(rhs_multi, (0, R), np.concatenate([a, b]), method="DOP853", rtol=rtol, atol=rtol/100).y[:, -1]
    a, b = y[:4], y[4:]; d = np.linalg.norm(b - a); acc += np.log(d/d0); b = a + (b - a)*d0/d
    out.append(acc/((k+1)*R))
    if (k+1) % 5000 == 0: print(f"[{tag}] t={(k+1)*R:.0f}  lambda*t={out[-1]*(k+1)*R:.1f}  {time.time()-t0:.0f}s", flush=True)
np.savez(f"bt_benettin_{tag}.npz", t=R*np.arange(1, len(out)+1), lam=np.array(out), rtol=rtol, d0=d0)
print(f"[{tag}] done", flush=True)
