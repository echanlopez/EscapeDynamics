# Saddle point of the ionization channel, its Hessian and the regularized linearization.
import numpy as np, sympy as sp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, quad
r,z,k,g=sp.symbols('rho z kappa g',real=True)
R=sp.sqrt(r**2+(z+2)**2)
U=-1/sp.sqrt(r**2+z**2)+k/R-k/(4*(z+1)); V=g**2/(2*r**2)*(1-(z+2)/R)**2
zz=sp.symbols('zz',positive=True)
print('V series', sp.simplify(sp.series(V.subs(z,zz-2),r,0,4)))
def dU(z,k): return -1/z**2-k/(z+2)**2+k/(4*(z+1)**2)
Ua=lambda z,k:1/z+k/(z+2)-k/(4*(z+1))
for kk,gg in ((0.6,1.45946e-5),(0.8,1/np.sqrt(10)/100)):
    zc=brentq(dU,-0.95,-0.3,args=(kk,))
    Uzz=2/zc**3+2*kk/(zc+2)**3-kk/(2*(zc+1)**3)
    Urr=1/abs(zc)**3-kk/(zc+2)**3
    # symbolic check
    Uzzs=float(sp.diff(U,z,2).subs({r:0,z:zc,k:kk})); Urrs=float(sp.limit(sp.diff(U,r,2).subs({z:sp.Float(zc,30),k:kk}),r,0))
    dw2=gg**2/(4*(zc+2)**4)
    print(kk,'zc',zc,'residual',dU(zc,kk),'xi_c',Ua(zc,kk))
    print('  Uzz',Uzz,Uzzs,'Urr',Urr,Urrs,'lambda',np.sqrt(-Uzz),'omega',np.sqrt(Urr),'dω/ω monopole',dw2/(2*Urr))
    # regularised linearisation numerically
    u,v=sp.symbols('u v',real=True)
    W=((u**2+v**2)*(k/R-k/(4*(z+1))-sp.Float(Ua(zc,kk),25))).subs({r:u*v,z:(u**2-v**2)/2})
    v0=np.sqrt(-2*zc); s={u:0,v:v0,k:kk}
    print('  reg: W_v',float(sp.diff(W,v).subs(s)),'nu_u^2',float(sp.diff(W,u,2).subs(s)),'(−2zc)^2ω²',4*zc**2*Urr,' W_vv',float(sp.diff(W,v,2).subs(s)),4*zc**2*Uzz,'W_uv',float(sp.diff(W,u,v).subs(s)))
