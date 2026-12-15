"""lambda vs starting distance from the planet at fixed C.  usage: python lyap_map_run.py {+|-} {+|-} [C]   (side of planet, sign of vy)"""
import sys, numpy as np
from lyap_map_lib import *
C = float(sys.argv[3]) if len(sys.argv) > 3 else 3.00262; T = 1500
tag = '' if C == 3.00262 else f'{C}_'
side = +1 if sys.argv[1] == "+" else -1; vs = +1 if sys.argv[2] == "+" else -1
ds = np.arange(0.02, 0.2001, 0.004)
rows = []
for d in ds:
    s0 = ic_axis(1 - mu + side*d, vs, C)
    lam, mind = lam_traj(s0, T)
    rows.append((d, lam[-1], lam[len(lam)//2 - 1], mind, len(lam)))
R = np.array(rows)
np.savez(f"lyapmap_{tag}{sys.argv[1]}_{sys.argv[2]}.npz", d=R[:, 0], lamT=R[:, 1], lamHalf=R[:, 2], mind=R[:, 3], nsteps=R[:, 4], T=T, C=C)
print(f"side {sys.argv[1]} vy {sys.argv[2]}: done, {len(R)} points, incomplete runs: {(R[:,4] < T).sum()}")
