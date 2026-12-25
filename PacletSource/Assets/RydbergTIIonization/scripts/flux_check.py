# Flux check: send the incoming flux through z=z_c into the atom, count hits of the section on the atom side before exit.
# Identity (area preservation): A_esc = 2 J_plane <N>
import numpy as np, sys
from periodic_orbits import plane, area
rng=np.random.default_rng(1)
def run(xi,k,g,zc,n,smax,ds=0.01):
    Jp,rm=plane(xi,k,g,zc)
    def pot(r,z):
        h=z+2;R=np.hypot(r,h);return -1/np.hypot(r,z)+k/R-k/(4*(z+1))+.5*g*g*r*r/(R*R+h*R)**2
    pm=np.sqrt(2*(xi-pot(0.,zc)))
    r=rng.uniform(-rm,rm,3*n);p=rng.uniform(-pm,pm,3*n);ok=p*p/2+pot(r,zc)<xi;r=r[ok];p=p[ok];pz=np.sqrt(2*(xi-pot(r,zc))-p*p)
    # lift: v>0, u=rho/v ; z=(u^2-v^2)/2
    q=np.hypot(r,zc);v=np.sqrt(q-zc);u=r/v;pu=v*p+u*pz;pv=u*p-v*pz
    hits=np.zeros(len(r));alive=np.arange(len(r));s=0
    def F(u,v):
        z=(u*u-v*v)/2;r=u*v;h=z+2;R=np.sqrt(r*r+h*h);D=R*R+h*R
        G=-xi+k/R-k/(4*(z+1))+.5*g*g*r*r/D**2;gr=-k*r/R**3+g*g*(r/D**2-r*r*(2*r+h*r/R)/D**3)
        gz=-k*h/R**3+k/(4*(z+1)**2)-g*g*r*r*(2*h+R+h*h/R)/D**3;Q=u*u+v*v
        return -(2*u*G+Q*(gr*v+gz*u)),-(2*v*G+Q*(gr*u-gz*v))
    X,L,H=0.1786178958448091,-0.2123418310626054,-0.06626458266981849
    y=[u,v,pu,pv]
    while len(alive) and s<smax:
        u,v,pu,pv=y;u0=u
        for d,c in ((X,(1-2*L)/2),(H,L),(1-2*(H+X),L),(H,(1-2*L)/2),(X,0)):
            u=u+d*ds*pu;v=v+d*ds*pv
            if c:
                a,b=F(u,v);pu=pu+c*ds*a;pv=pv+c*ds*b
        s+=ds;cr=(u0*u<0)&(v*v<-2*zc)   # both directions = both lifted copies
        hits[alive[cr]]+=1
        keep=(u*u-v*v)/2>zc-1e-12
        alive=alive[keep];y=[w[keep] for w in (u,v,pu,pv)]
    A=area(xi,k,g,np.sqrt(-2*zc))
    # hits counts pu>0 and pu<0; lifted section has v>0 and v<0 with pu>0: total area = J*<hits>
    print(f"xi={xi} k={k:.2f} n={len(hits)} trapped at smax={len(alive)} <hits>={hits.mean():.4f}+-{hits.std()/len(hits)**.5:.4f} J_plane={Jp:.5f} F_flux={Jp*hits.mean()/A:.5f} +- {Jp*hits.std()/len(hits)**.5/A:.5f}",flush=True)
T=(0.6000021300428405,1.45946e-5,-0.7393036774500943)
for xi in (-1.44,-1.4,-1.2,-1.0): run(xi,*T,60000,200)
