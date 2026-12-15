"""Benettin running lambda(t) for one orbit, T=20000 (same settings as chaotic_run.py).
usage: python lambda_run.py {tadpole|bigtadpole|horseshoe}"""
import sys, time, numpy as np
from cr3bp import lyapunov
from explore2 import ic
mu = 9.5e-4; T = 20000
r0 = {"tadpole": 1.03, "bigtadpole": 1.045, "horseshoe": 1.05}[sys.argv[1]]
t0 = time.time()
tl, lam = lyapunov(ic(r0, np.radians(60)), T, d0=1e-6, mu=mu, renorm_dt=1.0)
np.savez(f"lam_{sys.argv[1]}.npz", tl=tl, lam=lam, r0=r0)
n = len(lam)
print(f"{sys.argv[1]}: lam(T/4,T/2,T)={lam[n//4-1]:.5f} {lam[n//2-1]:.5f} {lam[-1]:.5f}  lam*T={lam[-1]*T:.1f}  {time.time()-t0:.0f}s")
