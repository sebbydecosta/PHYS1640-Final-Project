"""Chaos-threshold scan along the tadpole/horseshoe family.
Starts at azimuth theta0 on a circular Kepler orbit of radius r0 (explore2.ic), Sun-Jupiter mu.
For each (r0, theta0): Benettin lambda (d0=1e-6, renormalized every 1.0, DOP853 rtol 1e-10/atol 1e-12,
both trajectories integrated together), discriminant N = lam(T)T - lam(T/2)T/2, and orbit-type
diagnostics from every solver step: max |azimuth| (>= 175 deg means the orbit reaches L3),
min |azimuth| (passes in front of the planet), and min distance to the planet.
usage: python threshold_scan.py <tag> <r_start> <r_stop> <r_step> [T] [mu]   (mu default 9.5e-4)
Writes scan_<tag>.npz; resumes from a partial file if one exists."""
import sys, os, time, numpy as np
from scipy.integrate import solve_ivp
from lyap_map_lib import rhs2
from explore2 import ic

tag = sys.argv[1]; r_lo, r_hi, dr = map(float, sys.argv[2:5]); T = float(sys.argv[5]) if len(sys.argv) > 5 else 3000.0
mu = float(sys.argv[6]) if len(sys.argv) > 6 else 9.5e-4
thetas = [59.0, 60.0, 61.0]; d0 = 1e-6; R = 1.0
rs = np.round(np.arange(r_lo, r_hi + dr/2, dr), 6)
fn = f"scan_{tag}.npz"
done = {}
if os.path.exists(fn):
    old = np.load(fn)
    for row in old["rows"]: done[(round(row[0], 6), row[1])] = row

def run(r0, th):
    a = ic(r0, np.radians(th)); b = a + np.array([d0, 0, 0, 0])
    acc = 0.0; n = int(round(T/R)); lam_half = np.nan
    azmax, azmin, mind = 0.0, 180.0, np.inf
    for k in range(n):
        sol = solve_ivp(rhs2, (0, R), np.concatenate([a, b]), method="DOP853", rtol=1e-10, atol=1e-12, args=(mu,))
        y = sol.y
        az = np.abs(np.degrees(np.arctan2(y[1], y[0])))
        azmax = max(azmax, az.max()); azmin = min(azmin, az.min())
        mind = min(mind, np.hypot(y[0] - 1 + mu, y[1]).min())
        a, b = y[:4, -1], y[4:, -1]
        d = np.linalg.norm(b - a); acc += np.log(d/d0); b = a + (b - a)*d0/d
        if k + 1 == n//2: lam_half = acc/((k + 1)*R)
    lam = acc/T
    N = lam*T - lam_half*T/2
    return [r0, th, T, lam, lam_half, N, azmax, azmin, mind]

rows = list(done.values()); t0 = time.time()
for r0 in rs:
    for th in thetas:
        if (round(r0, 6), th) in done: continue
        rows.append(run(r0, th))
        np.savez(fn, rows=np.array(rows), thetas=thetas, T=T, mu=mu)
    last = [r for r in rows if round(r[0], 6) == round(r0, 6)]
    print(f"[{tag}] r0={r0:.4f}  N(59,60,61)=" + ", ".join(f"{r[5]:7.1f}" for r in last)
          + f"  azmax={max(r[6] for r in last):5.1f}  minD={min(r[8] for r in last):.4f}  {time.time()-t0:.0f}s", flush=True)
print(f"[{tag}] done", flush=True)
