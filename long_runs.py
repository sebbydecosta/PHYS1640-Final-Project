"""Longer (T=10000) re-runs of the ambiguous starting points from the fixed-C Lyapunov scans.
usage: python long_runs.py <first_index> <last_index_exclusive>"""
import sys, numpy as np
from lyap_map_lib import *
T = 10000
# (C, side, vy sign, d)
pts = [
 (3.00262,+1,-1,0.064),(3.00262,-1,+1,0.060),(3.00262,-1,+1,0.064),
 (3.00262,+1,+1,0.076),(3.00262,+1,+1,0.108),(3.00262,+1,+1,0.112),(3.00262,+1,+1,0.116),
 (3.00262,-1,-1,0.028),(3.00262,-1,-1,0.132),(3.00262,-1,-1,0.140),(3.00262,-1,-1,0.144),
 (3.00262,-1,-1,0.148),(3.00262,-1,-1,0.152),(3.00262,-1,-1,0.164),(3.00262,-1,-1,0.168),
 (2.992,+1,+1,0.076),(2.992,+1,+1,0.092),(2.992,+1,+1,0.096),(2.992,+1,+1,0.104),
 (2.992,-1,-1,0.136),(2.992,-1,-1,0.140),(2.992,-1,-1,0.144),(2.992,-1,-1,0.148),
 (2.992,-1,-1,0.160),(2.992,-1,-1,0.164),
 (3.00262,+1,-1,0.096),(3.00262,-1,+1,0.112),(2.992,+1,-1,0.104),   # high-lambda 'ambiguous' sanity checks
]
i0, i1 = int(sys.argv[1]), int(sys.argv[2])
rows = []
for C, side, vs, d in pts[i0:i1]:
    s0 = ic_axis(1 - mu + side*d, vs, C)
    lam, mind = lam_traj(s0, T)
    n = len(lam)
    rows.append((C, side, vs, d, lam[n//8-1], lam[n//4-1], lam[n//2-1], lam[-1], mind, n))
    print(f"C={C} side={side:+d} vy={vs:+d} d={d:.3f}: lam(T/8,T/4,T/2,T)={rows[-1][4]:.4f} {rows[-1][5]:.4f} {rows[-1][6]:.4f} {rows[-1][7]:.4f}  minD={mind:.4f}  n={n}", flush=True)
np.save(f"longruns_{i0}_{i1}.npy", np.array(rows))
