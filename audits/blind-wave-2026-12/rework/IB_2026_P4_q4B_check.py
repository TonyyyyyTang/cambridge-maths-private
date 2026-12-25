import sympy as sp
from scipy.integrate import quad
import numpy as np
x,t=sp.symbols('x t',real=True); m,h=sp.symbols('m hbar',positive=True); A=sp.pi**sp.Rational(-1,4)
g=1+sp.I*h*t/m; psi=A/sp.sqrt(g)*sp.exp(-x**2/(2*g))
U=sp.simplify((sp.I*h*sp.diff(psi,t)+h**2/(2*m)*sp.diff(psi,x,2))/psi)
print("U =",U); assert U==0
for M,H,T in [(1,1,0),(1,1,2.5),(2,.7,-3),(.5,1.3,4)]:
    G=1+1j*H*T/M; f=lambda s: abs(np.pi**-.25/np.sqrt(G)*np.exp(-s*s/(2*G)))**2
    L=12*abs(G); q=lambda k: quad(lambda s:s**k*f(s),-L,L,limit=300)[0]
    N,m1,m2=q(0),q(1),q(2); dx=np.sqrt(m2-m1**2); cl=np.sqrt((1+(H*T/M)**2)/2)
    print(round(N,10),round(m1,10),dx,cl); assert abs(N-1)<1e-8 and abs(dx-cl)<1e-7
print("PASS q4B")
