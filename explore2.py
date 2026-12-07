import numpy as np
from cr3bp import *
mu=9.5e-4
def ic(r,th):
    # barycentric polar; circular Kepler about barycenter, rotating-frame velocity tangential
    vt = r**-0.5 - r
    x,y=r*np.cos(th),r*np.sin(th)
    return np.array([x,y,-vt*np.sin(th),vt*np.cos(th)])
def run(s0,T=3000,n=30000):
    return rk45(s0,T,rtol=1e-11,atol=1e-13,mu=mu,n_out=n)
def phase(S):
    return np.degrees(np.unwrap(np.arctan2(S[:,1],S[:,0])))
if __name__=="__main__":
  for r,th in [(1.0,60),(1.01,60),(1.03,60),(1.05,60),(1.08,60),(1.10,60),(1.12,60)]:
      s0=ic(r,np.radians(th)); t,S=run(s0)
      ang=np.degrees(np.arctan2(S[:,1],S[:,0]))
      print(r,th,"C=%.5f"%jacobi(s0,mu),"ang min/max %.0f %.0f"%(ang.min(),ang.max()),"rmin/max %.3f %.3f"%(np.hypot(S[:,0],S[:,1]).min(),np.hypot(S[:,0],S[:,1]).max()),"min dist to m2 %.3f"%np.hypot(S[:,0]-1+mu,S[:,1]).min())
