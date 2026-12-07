import sys, numpy as np
from cr3bp import rk45, lyapunov, jacobi, delta_C
from dro import dro_ic, dro_for_C, mu
Ct = float(sys.argv[1]); T = 20000
d = dro_for_C(Ct); s0 = dro_ic(d)
t, S = rk45(s0, T, rtol=1e-11, atol=1e-13, mu=mu, n_out=40000)
d2 = np.hypot(S[:,0]-1+mu, S[:,1])
tl, lam = lyapunov(s0, T, d0=1e-6, mu=mu, renorm_dt=1.0)
n = len(lam)
print(f"C={Ct}: d0={d:.5f} dist-from-planet range [{d2.min():.4f},{d2.max():.4f}] maxdC={delta_C(S,mu).max():.1e} "
      f"lam@T/8,T/4,T/2,T={lam[n//8-1]:.5f} {lam[n//4-1]:.5f} {lam[n//2-1]:.5f} {lam[-1]:.5f} lam*T={lam[-1]*T:.1f}")
np.savez(f"dro_{Ct}.npz", t=t, S=S, tl=tl, lam=lam, s0=s0)
