"""Diagnostics for the large-tadpole run: (1) Jacobi-constant drift of the reference orbit,
(2) libration envelope of the reference orbit (azimuth min/max per libration cycle) out to T=200000."""
import numpy as np, time
from scipy.integrate import solve_ivp
from cr3bp import rhs, jacobi
from explore2 import ic
mu = 9.5e-4
s0 = ic(1.045, np.radians(60)); C0 = jacobi(s0, mu)
print("Jacobi drift of reference orbit at segment ends (from the divergence run):")
for k in range(8):
    f = np.load(f"bt_seg{k}.npz")["final"][:4]
    print(f"  t={(k+1)*25000:>6}: |C-C0| = {abs(jacobi(f, mu)-C0):.1e}")
t0 = time.time(); s = s0; rows = []
for k in range(8):
    te = np.linspace(k*25000, (k+1)*25000, 100001)
    sol = solve_ivp(rhs, (te[0], te[-1]), s, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=te, args=(mu,))
    s = sol.y[:, -1]
    ang = np.degrees(np.arctan2(sol.y[1], sol.y[0]))
    W = 4*1571*4                                       # ~4 libration periods per window (dt = 0.25)
    for j in range(0, len(ang) - W + 1, W):
        a = ang[j:j+W]; rows.append((te[j] + 2*1571, a.min(), a.max()))
R = np.array(rows); np.save("bt_libration.npy", R)
print(f"reference re-integration done in {time.time()-t0:.0f}s")
print("azimuth range (deg) per ~4-libration window [t_center, min, max]:")
for r in R[::max(1, len(R)//16)]: print(f"  t~{r[0]:>7.0f}: min {r[1]:6.1f}  max {r[2]:6.1f}")
print(f"overall: min {R[:,1].min():.1f}, max {R[:,2].max():.1f};  min-azimuth early (t<5e4) {R[R[:,0]<5e4,1].min():.1f}, late (t>1.2e5) {R[R[:,0]>1.2e5,1].min():.1f};"
      f"  max early {R[R[:,0]<5e4,2].max():.1f}, late {R[R[:,0]>1.2e5,2].max():.1f}")
