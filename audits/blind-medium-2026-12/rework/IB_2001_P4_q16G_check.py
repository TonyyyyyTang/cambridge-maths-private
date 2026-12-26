"""Canal: integrate h_x from the differential momentum and mass laws; compare with cubic; test w_c and branch claims."""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
y,F=sp.symbols('y F',positive=True);f=(1+2/F)*y**2-2*y**3/F
yc=(F+2)/3
assert sp.simplify(f.diff(y).subs(y,yc))==0 and sp.simplify(f.subs(y,yc)-(F+2)**3/(27*F))==0
wc=lambda F:np.sqrt(27*F/(F+2)**3)
def run(F,amp):       # g=H=W=1, U=sqrt F ; w = 1+amp*sech^2
    w=lambda x:1+amp/np.cosh(x)**2; wp=lambda x:-2*amp*np.tanh(x)/np.cosh(x)**2
    U=np.sqrt(F)
    def rhs(x,s):     # u u' + h' = 0, u'/u + w'/w + h'/h = 0
        u,h=s;hp=u*u*wp(x)/w(x)/(1-u*u/h);return [-hp/u,hp]
    s=solve_ivp(rhs,(-12,12),[U,1],rtol=1e-10,atol=1e-12,max_step=.05,dense_output=True)
    h=s.y[1];res=np.abs(1/w(s.t)**2-((1+2/F)*h**2-2/F*h**3)).max()
    return h[np.argmin(abs(s.t))],res
for F0 in [.1,.5,.9,1.2,3,10]:
    for amp in [.6*(wc(F0)-1),.3,3.]:
        h,res=run(F0,amp);assert res<1e-6
        if amp>0: assert (h>1)==(F0<1); assert h<1+F0/2
        else: assert (h<1)==(F0<1)
        print(f"F={F0}: w_c/W={wc(F0):.4f}, w/W={1+amp:.4f} -> h/H={h:.4f}, cubic residual {res:.1e}")
    # no root just below w_c, two just above
    for q,nr in [(.999,0),(1.001,2)]:
        r=np.roots([-2/F0,1+2/F0,0,-1/(q*wc(F0))**2]);r=r[(abs(r.imag)<1e-9)&(r.real>0)];assert len(r)==nr
print("positive real roots: none for w slightly below w_c, two slightly above")
