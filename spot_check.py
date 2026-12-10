"""Rerun a sample of starts classified 'regular' in the T=1500 maps to T=10000."""
import numpy as np
from lyap_map_lib import *
T = 10000
pts = [  # (C, side, vy sign, d)
 (3.00262,+1,-1,0.048),(3.00262,+1,-1,0.056),(3.00262,-1,+1,0.052),   # retrograde island
 (3.00262,+1,+1,0.120),(3.00262,+1,+1,0.160),                          # far outer prograde (edge, deep)
 (2.992,+1,-1,0.080),(2.992,+1,+1,0.150),
]
rows = []
for C, side, vs, d in pts:
    lam, mind = lam_traj(ic_axis(1 - mu + side*d, vs, C), T); n = len(lam)
    rows.append((C, side, vs, d, lam[n//8-1], lam[n//4-1], lam[n//2-1], lam[-1], mind, n))
    print(f"C={C} side={side:+d} vy={vs:+d} d={d:.3f}: lam(T/8,T/4,T/2,T)={rows[-1][4]:.5f} {rows[-1][5]:.5f} {rows[-1][6]:.5f} {rows[-1][7]:.5f}"
          f"  ratio T/(T/2)={rows[-1][7]/rows[-1][6]:.2f}  lam*T={rows[-1][7]*T:.1f}  minD={mind:.4f}", flush=True)
np.save("spot_check.npy", np.array(rows))
