import numpy as np
from cr3bp import rk45, lyapunov, jacobi, delta_C
from explore2 import ic
mu = 9.5e-4; T = 20000
s0 = ic(1.07, np.radians(60))
t, S = rk45(s0, T, rtol=1e-11, atol=1e-13, mu=mu, n_out=40000)
tl, lam = lyapunov(s0, T, d0=1e-6, mu=mu, renorm_dt=1.0)
n = len(lam)
print(f"C={jacobi(s0,mu):.5f} maxdC={delta_C(S,mu).max():.1e} lam@T/8,T/4,T/2,T={lam[n//8-1]:.4f} {lam[n//4-1]:.4f} {lam[n//2-1]:.4f} {lam[-1]:.4f}")
np.savez("chaotic_1.07.npz", t=t, S=S, tl=tl, lam=lam, s0=s0)
