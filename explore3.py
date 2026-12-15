import numpy as np, time
from cr3bp import *
from explore2 import ic
mu=9.5e-4
for r,th in [(1.0,60),(1.03,60),(1.05,60),(1.065,60),(1.07,60),(1.075,60)]:
    s0=ic(r,np.radians(th))
    t0=time.time()
    t,lam=lyapunov(s0,1000,mu=mu,renorm_dt=1.0)
    print(r,"lam(250,500,1000)= %.4f %.4f %.4f"%(lam[249],lam[499],lam[-1]),"%.1fs"%(time.time()-t0))
