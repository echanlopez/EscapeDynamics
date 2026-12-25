# Lyapunov periodic orbit over the saddle, its multiplier and action; flux through the plane z=z_c
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
def mk(xi,k,g):
    def G(u,v):
        z=(u*u-v*v)/2;r=u*v;h=z+2;R=np.sqrt(r*r+h*h);D=R*R+h*R
        g0=-xi+k/R-k/(4*(z+1))+.5*g*g*r*r/D/D
        gr=-k*r/R**3+g*g*(r/D**2-r*r*(2*r+h*r/R)/D**3)
        gz=-k*h/R**3+k/(4*(z+1)**2)-g*g*r*r*(2*h+R+h*h/R)/D**3
        Q=u*u+v*v
        return Q*g0,2*u*g0+Q*(gr*v+gz*u),2*v*g0+Q*(gr*u-gz*v)
    def f(s,y):
        _,a,b=G(y[0],y[1]);return [y[2],y[3],-a,-b,y[2]**2+y[3]**2,y[0]**2+y[1]**2]
    return G,f
def ret(v,p,xi,k,g):
    G,f=mk(xi,k,g);q=4-2*G(0,v)[0]-p*p
    if q<=0:return None
    e1=lambda s,y:y[0]; e1.direction=1;e1.terminal=True
    e2=lambda s,y:(y[0]*y[0]-y[1]*y[1])/2+.985;e2.terminal=True
    e3=lambda s,y:y[1]-.02;e3.terminal=True
    s1=solve_ivp(f,[0,1e-3],[0,v,np.sqrt(q),p,0,0],rtol=1e-12,atol=1e-13)
    s=solve_ivp(f,[1e-3,30],s1.y[:,-1],rtol=1e-12,atol=1e-13,events=[e1,e2,e3])
    return s
def side(v,xi,k,g):
    s=ret(v,0,xi,k,g)
    return -1 if len(s.t_events[1]) else (+1 if len(s.t_events[2]) else np.sign(-s.y[3,-1]))
def solve(xi,k,g,zc):
    vc=np.sqrt(-2*zc);a,b=.35,vc+1e-9
    # inside -> goes to atom (+1), outside -> surface (-1); scan down from vc
    vs=np.linspace(vc,.4,60);sg=[side(x,xi,k,g) for x in vs]
    for i in range(59):
        if sg[i]==-1 and sg[i+1]==1:
            lo,hi=vs[i+1],vs[i]
            for _ in range(48):
                m=(lo+hi)/2
                if side(m,xi,k,g)==1:lo=m
                else:hi=m
            return (lo+hi)/2
    return None
def action(v,xi,k,g):
    # follow half period (u=0 -> u=0 falling), use symmetry
    G,f=mk(xi,k,g);q=4-2*G(0,v)[0]
    e=lambda s,y:y[2];e.terminal=True;e.direction=-1
    s=solve_ivp(f,[0,20],[0,v,np.sqrt(q),0,0,0],rtol=1e-12,atol=1e-13,events=e)
    y=s.y[:,-1];return 4*y[4],4*y[5],4*s.t[-1],(y[0]**2-y[1]**2)/2,y[0]*y[1],y[3]
def plane(xi,k,g,zc):
    def F(r):
        h=zc+2;R=np.hypot(r,h);D=R*R+h*R
        return xi+1/np.hypot(r,zc)-k/R+k/(4*(zc+1))-.5*g*g*r*r/D/D
    if F(50)>0:return np.inf,np.inf
    rm=brentq(F,1e-9,50);return 4*quad(lambda th:np.sqrt(max(0,2*F(rm*np.sin(th))))*rm*np.cos(th),0,np.pi/2,limit=200)[0],rm
def area(xi,k,g,vm):
    G,_=mk(xi,k,g);return 2*quad(lambda v:2*np.sqrt(4-2*G(0,v)[0]),0,vm)[0]
if __name__=='__main__':
    for k,g,zc,xc,w in ((0.6000021300428405,1.45946e-5,-0.7393036774500943,-1.4520791402185163,1.4748899),(0.8,.0031622776601683794,-0.7140090286704277,-1.4777769411626143,1.5398143)):
        for xi in (-1.45,-1.44,-1.42,-1.4,-1.3,-1.2,-1,-.8,-.5,-.3,-.2):
            v=solve(xi,k,g,zc)
            if v is None:print(k,xi,'no PO found');continue
            J,T,S,zm,rm,pv=action(v,xi,k,g);Jp=plane(xi,k,g,zc)[0];A=area(xi,k,g,np.sqrt(-2*zc))
            G,f=mk(xi,k,g)
            def fv(s,Y):
                y=Y[:4];M=Y[4:].reshape(4,4);a=f(s,[*y,0,0])[:4];h=1e-5;H=np.zeros((2,2))
                for q in range(2):
                    e=np.zeros(2);e[q]=h
                    p=G(y[0]+e[0],y[1]+e[1]);m=G(y[0]-e[0],y[1]-e[1]);H[0,q]=(p[1]-m[1])/(2*h);H[1,q]=(p[2]-m[2])/(2*h)
                D=np.zeros((4,4));D[0,2]=D[1,3]=1;D[2:,:2]=-H
                return np.concatenate([a,(D@M).ravel()])
            # quarter period only (stay on PO); instability exponent from half-orbit product via symmetry
            q=4-2*G(0,v)[0];S4=S/4
            Y=solve_ivp(fv,[0,S4],np.concatenate([[0,v,np.sqrt(q),0],np.eye(4).ravel()]),rtol=1e-11,atol=1e-12).y[4:,-1].reshape(4,4)
            # time reversal about turning point: M_half = R Y^-1 R Y, R=diag(1,1,-1,-1); then u-reflection
            Rr=np.diag([1,1,-1,-1.]);Su=np.diag([-1,1,-1,1.]);Mh=Su@Rr@np.linalg.inv(Y)@Rr@Y
            ev=np.linalg.eigvals(Mh);lam=np.log(abs(ev).max())/(S/2)
            print(f"k={k:.2f} xi={xi} vPO={v:.6f} zPO={-v*v/2:.5f} rho_max={rm:.4f} T={T:.4f} S={S:.4f} chi_s={lam:.4f} chi_t={lam*S/T:.4f} J={J:.5f} Jlin={2*np.pi*(xi-xc)/w:.5f} Jplane={Jp:.5f} A={A:.5f} 2J/A={2*J/A:.5f} pvres={pv:.1e}")
