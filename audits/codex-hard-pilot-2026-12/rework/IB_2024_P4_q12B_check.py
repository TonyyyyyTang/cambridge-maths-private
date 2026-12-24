import sympy as sp
from mpmath import mp, quad, exp, mpc, inf, fabs, cos, sin, linspace
mp.dps=20
# (i)
t=sp.symbols('t',positive=True)
for t0,p in ((0.7,mpc(1.3,2)),(2,mpc(.5,-1))):
    assert abs(quad(lambda s:exp(-p*s),[t0,t0+5,t0+20,t0+100])-exp(-p*t0)/p)<1e-10
# (ii) forward transform for complex m; jump and ODE
for m in (mpc(1,0),mpc(.8,1.7),mpc(.6,-2)):
    for k in (0,1.1,-2.3):
        g=quad(lambda x:exp(-m*x)/(2*m)*(exp(-1j*k*x)+exp(1j*k*x)),linspace(0,80,81))
        assert abs(g-1/(k*k+m*m))<1e-12
# (ii)+(iii) with bump f=(1-y^2)^3 on [-1,1]: Laplace transform of d'Alembert = Green convolution
f=lambda y:(1-y*y)**3 if abs(y)<1 else 0
F=lambda y:(lambda y:y-y**3+3*y**5/5-y**7/7)(max(-1,min(1,y)))   # antiderivative
u=lambda T,x:(F(x+T)-F(x-T))/2
for x in (0.3,-1.7,2.5):
    for p in (mpc(1,0),mpc(.7,1.5)):
        br=sorted({0,abs(1-x),abs(1+x),abs(x)})+[abs(x)+2+5*j for j in range(12)]
        lap=quad(lambda T:exp(-p*T)*u(T,x),br)
        pts=sorted({-1,1}|({x} if abs(x)<1 else set()))
        U=quad(lambda y:exp(-p*abs(x-y))/(2*p)*f(y),pts)
        print(x,p,abs(lap-U)); assert abs(lap-U)<1e-9
# wave equation + data for generic smooth f
T,x=sp.symbols('T x'); a=sp.exp(-x**2)*sp.sin(x+1); y=sp.symbols('y')
A=sp.Function('A')                       # A' = f
w=(A(x+T)-A(x-T))/2
assert sp.simplify((sp.diff(w,T,2)-sp.diff(w,x,2)).doit())==0
assert w.subs(T,0)==0 and sp.simplify(sp.diff(w,T).subs(T,0).doit()-sp.diff(A(x),x))==0
print("PASS")
