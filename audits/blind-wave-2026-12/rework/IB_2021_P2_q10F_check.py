import sympy as sp, numpy as np
x,s,t=sp.symbols('x s t',real=True)
# polynomial claim: exact p_n for g(s)=s(1-s), n=3, compared with the convolution defined by k_n
g=lambda u: u*(1-u)
n=3; c=sp.integrate((1-t**2)**n,(t,-1,1))
p=sp.Poly(sp.integrate(sp.expand((1-(x-s)**2)**n*g(s)),(s,0,1))/c,x)
assert p.degree()<=2*n
from scipy.integrate import quad
kn=lambda u: (1-u*u)**n/float(c) if abs(u)<=1 else 0.0
G=lambda u: u*(1-u) if 0<=u<=1 else 0.0
for v in (0,0.13,0.5,0.9,1):
    q=quad(lambda u:kn(u)*G(v-u),-1,1,points=sorted({max(-1,v-1),min(1,v)}),limit=200)[0]
    assert abs(q-float(p.eval(v)))<1e-9
print("p_3 is a polynomial of degree",p.degree(),"and equals k_3*g on [0,1]")
# c_n lower bound, tail bound
for n in range(1,41):
    c=sp.integrate(sp.expand((1-t**2)**n),(t,-1,1)); assert c>=sp.Rational(2,n+1)
for n in (10,100,1000):
    for d in (.1,.3,.7):
        cn=quad(lambda u:(1-u*u)**n,-1,1,points=[0],limit=500)[0]
        tail=2*quad(lambda u:(1-u*u)**n,d,1,limit=500)[0]/cn
        assert tail<=(n+1)*(1-d*d)**n+1e-9
print("c_n>=2/(n+1) and the tail bound hold")
# uniform convergence for a non-smooth g with g(0)=g(1)=0
g=lambda u: np.minimum(u,1-u)*np.sign(np.sin(9*u))*np.abs(np.sin(9*u))**.5
S=(np.arange(40000)+.5)/40000; gx=g(S); errs=[]
for n in (10,100,1000,10000):
    U=(np.arange(80000)+.5)/40000-1; cn=((1-U*U)**n).mean()*2
    X=np.linspace(0,1,201)
    fn=np.array([((1-(v-S)**2)**n*gx).mean()/cn for v in X]); errs.append(np.abs(fn-g(X)).max())
print("sup errors n=10,100,1000,10000:",np.round(errs,4)); assert all(a>b for a,b in zip(errs,errs[1:])) and errs[-1]<.1
