import sympy as sp
x,t=sp.symbols('x t',real=True); w,c,T,M,lam=sp.symbols('omega c T M lambda',positive=True); R,S=sp.symbols('R S')
yl=sp.exp(sp.I*w*(t-x/c))+R*sp.exp(sp.I*w*(t+x/c)); yr=S*sp.exp(sp.I*w*(t-x/c))
eqs=[(yl-yr).subs(x,0),(M*sp.diff(yr,t,2)-T*(sp.diff(yr,x)-sp.diff(yl,x))).subs(x,0)]
eqs=[sp.simplify(e*sp.exp(-sp.I*w*t)) for e in eqs]
s=sp.solve(eqs,[R,S],dict=True)[0]; sub={M:lam*T/(w*c)}
r=sp.simplify(s[R].subs(sub)); q=sp.simplify(s[S].subs(sub)); print("R =",r," S =",q)
assert sp.simplify(q-2/(2+sp.I*lam))==0 and sp.simplify(r+sp.I*lam/(2+sp.I*lam))==0
import cmath,math
for L in (1e-3,.3,2,7,1e3):
    rv,qv=complex(r.subs(lam,L)),complex(q.subs(lam,L)); f=math.atan(L/2)
    assert abs(rv-L/math.hypot(2,L)*cmath.exp(-1j*(math.pi/2+f)))<1e-12
    assert abs(qv-2/math.hypot(2,L)*cmath.exp(-1j*f))<1e-12 and abs(abs(rv)**2+abs(qv)**2-1)<1e-12
assert sp.limit(q,lam,0)==1 and sp.limit(r/lam,lam,0)==-sp.I/2 and sp.limit(r,lam,sp.oo)==-1 and sp.limit(q*lam,lam,sp.oo)==-2*sp.I
print("amplitudes, phases, energy balance, limits OK")
# time-domain test: real incident pulse on x<0 with a mass; energy in = energy out, and response at frequency w matches S
import numpy as np
c0=T0=1.; M0=1.5; dt=.002; tt=np.arange(0,200,dt); w0=1.1; inc=np.sin(w0*tt)*(1-np.exp(-tt))
# d'Alembert: M Y'' = -(2T/c)(Y' - inc')  -> integrate once: M Y' = -(2T/c)(Y-inc)
Y=np.zeros_like(tt)
for i in range(len(tt)-1):
    g=lambda y,u:-2*T0/c0/M0*(y-u); k=g(Y[i],inc[i]); Y[i+1]=Y[i]+dt/2*(k+g(Y[i]+dt*k,inc[i+1]))
L=M0*w0*c0/T0; m=tt>120; pred=2/math.hypot(2,L)*np.sin(w0*tt-math.atan(L/2)); print("time-domain max error",np.max(np.abs(Y-pred)[m])); assert np.max(np.abs(Y-pred)[m])<1e-4
