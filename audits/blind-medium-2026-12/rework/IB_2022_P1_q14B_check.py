import sympy as sp, numpy as np
from scipy.integrate import quad
x,t=sp.symbols('x t',real=True); m,w,h,a=sp.symbols('m omega hbar a',positive=True)
F=sp.Function('F')(t);G=sp.Function('G')(t);N=sp.Function('N')(t)
p=N*sp.exp(-F*x**2+G*x)
r=sp.expand(sp.simplify((sp.I*h*p.diff(t)+h**2/(2*m)*p.diff(x,2)-m*w**2*x**2*p/2)/p))
sub={F.diff(t):-2*sp.I*h*F**2/m+sp.I*m*w**2/(2*h),G.diff(t):-2*sp.I*h*F*G/m,N.diff(t):sp.I*h/(2*m)*(G**2-2*F)*N}
assert sp.simplify(r.subs(sub))==0; print("ODE conditions make Schrodinger residual vanish")
A=m*w/(2*h);z=a+sp.I*w*t;f=A*sp.tanh(z);g=sp.sqrt(m*w/h)*sp.sech(z)
r1=sp.diff(f,t)-(-2*sp.I*h*f**2/m+sp.I*m*w**2/(2*h));r2=sp.diff(g,t)+2*sp.I*h*f*g/m
assert sp.simplify(r1.rewrite(sp.exp))==0 and sp.simplify(r2.rewrite(sp.exp))==0; print("A = m w/(2 hbar) satisfies both ODEs")
# numerics: hbar=.8,m=1.3,w=1.7,a=.6. Integrate N ODE; compute <x>, variance, norm by quadrature
H,M,W,aa=.8,1.3,1.7,.6
ff=lambda s:M*W/(2*H)*np.tanh(aa+1j*W*s); gg=lambda s:np.sqrt(M*W/H)/np.cosh(aa+1j*W*s)
def lnN(s):
    k=lambda u:1j*H/(2*M)*(gg(u)**2-2*ff(u)); return quad(lambda u:k(u).real,0,s)[0]
n0=None
for s in(0,.3,.9,1.5,2.4):
    d=lambda y:np.exp(2*lnNs-2*ff(s).real*y*y+2*gg(s).real*y); lnNs=lnN(s)
    I0=quad(d,-15,15,limit=300)[0];I1=quad(lambda y:y*d(y),-15,15,limit=300)[0]/I0;I2=quad(lambda y:y*y*d(y),-15,15,limit=300)[0]/I0
    hh=np.sqrt(H/(M*W))*np.cos(W*s)/np.sinh(aa); var=H/(2*M*W)*(np.sinh(aa)**2+np.cos(W*s)**2)/(np.sinh(aa)*np.cosh(aa))
    n0=n0 or I0; print(f"t={s}: <x>={I1:.8f} h={hh:.8f} var={I2-I1**2:.8f} formula={var:.8f} norm ratio={I0/n0:.8f}")
    assert abs(I1-hh)<1e-7 and abs(I2-I1**2-var)<1e-7 and abs(I0/n0-1)<1e-7
