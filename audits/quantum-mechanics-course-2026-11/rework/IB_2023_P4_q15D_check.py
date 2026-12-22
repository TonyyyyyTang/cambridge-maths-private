import sympy as sp, numpy as np
from scipy.linalg import eigh_tridiagonal
hb,m,q,g,b=sp.symbols('hbar m q gamma beta',positive=True)
X=sp.symbols('x1:4',real=True); f=sp.Function('f')(*X); e=sp.LeviCivita
xo=lambda i:(lambda u:X[i]*u); po=lambda i:(lambda u:-sp.I*hb*sp.diff(u,X[i]))
def Lo(i): return lambda u:sum(e(i,j,k)*X[j]*po(k)(u) for j in range(3) for k in range(3) if e(i,j,k)!=0)
com=lambda A,B,u:sp.expand(A(B(u))-B(A(u)))
for i in range(3):
    for j in range(3):
        for T in (Lo,xo,po):
            rhs=sum(sp.I*hb*e(i,j,k)*T(k)(f) for k in range(3))
            assert sp.expand(com(Lo(i),T(j),f)-rhs)==0
L2=lambda u:sp.expand(sum(Lo(i)(Lo(i)(u)) for i in range(3)))
for i in range(3): assert com(L2,Lo(i),f)==0
r=sp.sqrt(sum(t**2 for t in X)); U=sp.Function('U')
p2=lambda u:sp.expand(sum(po(i)(po(i)(u)) for i in range(3)))
for i in range(3):
    assert com(Lo(i),p2,f)==0
    assert sp.simplify(Lo(i)(U(r)).doit())==0
assert com(L2,p2,f)==0
# [L^2, U(r)] on an explicit function with a non-trivial angular part
t=X[0]*sp.exp(X[1])+X[2]**2*X[0]; V=1/r
assert sp.simplify(L2(V*t)-V*L2(t))==0
# recurrence
R=sp.symbols('r',positive=True); a=sp.symbols('a0:7'); F=sum(a[n]*R**n for n in range(7))
RR=F*sp.exp(-g*R)
ode=sp.expand(sp.simplify((sp.diff(RR,R,2)+2/R*sp.diff(RR,R)+(b/R-g**2)*RR)*sp.exp(g*R)*R))
for n in range(1,7):
    assert sp.expand(ode.coeff(R,n-1)-(n*(n+1)*a[n]-(2*g*n-b)*a[n-1]))==0
# ground state
be=2*m*q**2/hb**2; g1=be/2; E1=-m*q**4/(2*hb**2); a0=hb**2/(m*q**2)
assert sp.simplify(-hb**2*g1**2/(2*m)-E1)==0 and sp.simplify(g1*a0-1)==0
R1=2*g**sp.Rational(3,2)*sp.exp(-g*R)
assert sp.simplify((sp.diff(R1,R,2)+2/R*sp.diff(R1,R)+(2*g/R-g**2)*R1))==0
assert sp.simplify(sp.integrate(R1**2*R**2,(R,0,sp.oo))-1)==0
rm=sp.integrate(R1**2*R**3,(R,0,sp.oo)); assert sp.simplify(rm-3/(2*g))==0
assert sp.simplify(rm.subs(g,g1)-sp.Rational(3,2)*a0)==0
# independent numerics, hbar=m=q=1: u=rR, levels -1/(2N^2); l=1 lies above
h=0.01; s=np.arange(1,12000)*h
lev=lambda l:eigh_tridiagonal(1/h**2-1/s+l*(l+1)/(2*s**2),-np.ones(len(s)-1)/(2*h**2),select='i',select_range=(0,2))
w,v=lev(0); assert np.allclose(w,[-1/2,-1/8,-1/18],atol=2e-4)
assert abs(np.sum(s*v[:,0]**2)-1.5)<1e-3
assert lev(1)[0][0]>w[0]+0.3
# non-terminating series grows like exp(+gamma r): beta=2, gamma=0.8 (not 1/N)
gm,bt=.8,2.; val=[]
for rr in (30.,40.):
    c=S=1.
    for n in range(1,600): c*=(2*gm*n-bt)/(n*(n+1))*rr; S+=c
    val.append(np.log(abs(S))-gm*rr)
assert abs((val[1]-val[0])/10-gm)<0.1
print("PASS IB/2023/P4/q15D: commutators, recurrence, E1=-mq^4/2hbar^2, C=2gamma^(3/2), <r>=3a0/2")
