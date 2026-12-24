import sympy as s, numpy as np
from scipy.integrate import solve_ivp
x=s.symbols('x',real=True); m,h,k=s.symbols('m hbar k',positive=True)
p=lambda u:-s.I*h*s.diff(u,x)
F=s.Function('f')(x); u=s.Function('u')(x)
assert s.simplify(F*p(u)-p(F*u)-s.I*h*s.diff(F,x)*u)==0
def H(sg,f,u):
    w=p(u)-sg*s.I*f*u; return (p(w)+sg*s.I*f*w)/(2*m)
for sg in (1,-1): assert s.simplify(s.expand(H(sg,F,u)-p(p(u))/(2*m)-(F**2-sg*h*s.diff(F,x))/(2*m)*u))==0
f=2*m*s.tanh(2*m*x/h)
assert s.simplify((f**2+h*s.diff(f,x))/(2*m)-2*m)==0
Vp=2*m-4*m/s.cosh(2*m*x/h)**2
assert s.simplify(((f**2-h*s.diff(f,x))/(2*m)-Vp).rewrite(s.exp))==0
psi=(h*k+2*s.I*m*s.tanh(2*m*x/h))*s.exp(s.I*k*x)
r=p(p(psi))/(2*m)+Vp*psi-(h**2*k**2/(2*m)+2*m)*psi
assert s.simplify(r.rewrite(s.exp))==0
# direct scattering integration, no use of the transformation
for M,hb,K in [(1,1,.7),(.6,1.3,2.),(2,1,.3)]:
    X=20*hb/(2*M)
    rhs=lambda t,y:[y[1],(-4*M/np.cosh(2*M*t/hb)**2-hb**2*K**2/(2*M))*2*M/hb**2*y[0]]
    y0=np.exp(1j*K*X); so=solve_ivp(rhs,[X,-X],[y0,1j*K*y0],rtol=1e-10,atol=1e-12)
    a,b=so.y[:,-1]; I=(a+b/(1j*K))/2*np.exp(1j*K*X); Rf=(a-b/(1j*K))/2*np.exp(-1j*K*X)
    t=1/I; ex=(hb*K+2j*M)/(hb*K-2j*M); print('R',abs(Rf/I)**2,'T',abs(t)**2,'t',t,'expected',ex); assert abs(t-ex)<1e-6 and abs(Rf/I)<1e-6
print('PASS')
