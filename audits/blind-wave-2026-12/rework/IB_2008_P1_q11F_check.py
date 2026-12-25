import sympy as sp, numpy as np
from math import factorial
# sharpness: phi=Mx, h-k=1 gives exact equality in the bound
s,t,M=sp.symbols('s t M',positive=True)
d=sp.Integer(1)
for n in range(1,7):
    d=sp.integrate(M*d.subs(t,s) if n>1 else M,(s,0,t))
    assert sp.simplify(d-M**n*t**n/sp.factorial(n))==0
print("linear case attains M^n t^n/n! for n=1..6")
# nonlinear case, M=3
T=np.linspace(0,1,4001); dt=T[1]-T[0]; m=3.
phi=lambda x,t:m*np.sin(x)+t*t
g=np.cos(5*T)
def F(h):
    v=phi(h,T); return g+np.concatenate([[0],np.cumsum((v[1:]+v[:-1])/2*dt)])
rng=np.random.default_rng(0); worst=0
for _ in range(20):
    h=np.polyval(rng.normal(size=4),T); k=h+rng.uniform(.1,1)*np.cos(rng.uniform(0,6)*T)
    D=abs(h-k).max(); a,b=h,k
    for n in range(1,9):
        a,b=F(a),F(b); bd=m**n*T**n/factorial(n)*D
        assert (abs(a-b)<=bd+1e-6).all(); worst=max(worst,(abs(a-b)[1000:]/bd[1000:]).max())
print("max ratio difference/bound:",worst)
print("M=3: smallest n with M^n/n!<1:",next(n for n in range(1,50) if m**n/factorial(n)<1))
a,b=np.zeros_like(T),50*np.ones_like(T)
for _ in range(60): a,b=F(a),F(b)
print("iterates from two starts agree:",abs(a-b).max(),"; residual:",abs(F(a)-a).max())
