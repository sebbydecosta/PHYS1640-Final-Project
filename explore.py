import numpy as np
from cr3bp import *
mu=9.5e-4
# L4 location
xL4, yL4 = 0.5-mu, np.sqrt(3)/2
# tadpole: displace from L4 radially/small velocity
def run(s0,T=400):
    t,S=rk45(s0,T,rtol=1e-11,atol=1e-13,mu=mu,n_out=8000)
    return t,S
for dx in [0.02,0.05,0.1]:
    s0=[xL4+dx,yL4,0,0]
    t,S=run(s0)
    ang=np.arctan2(S[:,1],S[:,0]+0)  # angle in rotating frame about barycenter
    print("tadpole dx",dx,"C",jacobi(s0,mu),"ang range deg",np.degrees(ang.min()),np.degrees(ang.max()), "r range",np.hypot(S[:,0],S[:,1]).min(),np.hypot(S[:,0],S[:,1]).max())
