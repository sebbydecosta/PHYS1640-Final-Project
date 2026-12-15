"""Benettin lambda(t) for the three DROs, T=20000 (same settings as lambda_run.py)."""
import numpy as np, time
from cr3bp import lyapunov
from dro import dro_ic, dro_for_C, mu
for C in [3.00262, 2.9998, 2.992]:
    t0 = time.time(); s0 = dro_ic(dro_for_C(C))
    tl, lam = lyapunov(s0, 20000, d0=1e-6, mu=mu, renorm_dt=1.0)
    np.savez(f"dro_lam_{C}.npz", tl=tl, lam=lam, s0=s0)
    print(f"DRO C={C}: lambda(T)={lam[-1]:.5f}  lambda*T={lam[-1]*20000:.1f}  {time.time()-t0:.0f}s", flush=True)
