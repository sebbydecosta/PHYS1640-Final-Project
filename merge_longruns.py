"""Combine the batch outputs of long_runs.py (longruns_<i0>_<i1>.npy) into longruns_all.npy,
dropping any duplicate starting points (same C, side, vy sign, d)."""
import glob, re, numpy as np
files = sorted(f for f in glob.glob("longruns_*.npy") if re.fullmatch(r"longruns_\d+_\d+\.npy", f))
R = np.vstack([np.load(f) for f in files])
_, keep = np.unique(np.round(R[:, :4], 6), axis=0, return_index=True)
R = R[np.sort(keep)]
np.save("longruns_all.npy", R)
print(f"merged {len(files)} files -> longruns_all.npy ({len(R)} starting points)")
