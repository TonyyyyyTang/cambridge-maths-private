import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y,z,t=sp.symbols('x y z t',real=True); L,g,r,p0,w=sp.symbols('L g rho p_0 omega',positive=True); A,B=sp.symbols('A B')
k=sp.sqrt(5)*sp.pi/L; W=sp.sqrt(g*k); X=sp.cos(sp.pi*x/L)*sp.cos(2*sp.pi*y/L)
def test(H,F,om):
    phi=sp.exp(k*z)*X*F; eta=X*H; p=p0*X*sp.cos(om*t)
    e=[sum(sp.diff(phi,s,2) for s in (x,y,z)), sp.diff(phi,x).subs(x,0),sp.diff(phi,x).subs(x,L),
       sp.diff(phi,y).subs(y,0),sp.diff(phi,y).subs(y,L),
       sp.diff(phi,z).subs(z,0)-sp.diff(eta,t), r*sp.diff(phi,t).subs(z,0)+p+r*g*eta]
    return [sp.simplify(q) for q in e]
H=-k*p0/(r*(W**2-w**2))*sp.cos(w*t)+A*sp.cos(W*t)+B*sp.sin(W*t)
F=p0*w/(r*(W**2-w**2))*sp.sin(w*t)+W/k*(-A*sp.sin(W*t)+B*sp.cos(W*t))
print("off resonance residuals",test(H,F,w)); assert not any(test(H,F,w))
H1=-k*p0/(2*r*W)*t*sp.sin(W*t)+A*sp.cos(W*t)+B*sp.sin(W*t); F1=sp.diff(H1,t)/k
print("resonance residuals",test(H1,F1,W)); assert not any(test(H1,F1,W))
# independent numerical integration of H'=kF, F'=-gH-(p0/rho)cos wt from rest
kn=np.sqrt(5)*np.pi/2; gn,pr=9.81,.3; Wn=np.sqrt(gn*kn)
for om in (.5*Wn,.9*Wn,Wn,1.5*Wn):
    T=np.linspace(0,60,6001)
    s=solve_ivp(lambda t,u:[kn*u[1],-gn*u[0]-pr*np.cos(om*t)],(0,60),[0,0],t_eval=T,rtol=1e-10,atol=1e-12)
    ex=-kn*pr/(2*Wn)*T*np.sin(Wn*T) if om==Wn else -kn*pr/(Wn**2-om**2)*(np.cos(om*T)-np.cos(Wn*T))
    print("omega/Omega",round(om/Wn,2),"max|H| t<30:",abs(s.y[0][:3001]).max(),"t<60:",abs(s.y[0]).max(),"err",abs(s.y[0]-ex).max())
    assert abs(s.y[0]-ex).max()<1e-5
