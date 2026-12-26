import sympy as sp, numpy as np
x=sp.symbols('x',real=True); w=sp.exp(-x**2/2)
He=[sp.expand(sp.simplify((-1)**n*sp.exp(x**2/2)*sp.diff(w,x,n))) for n in range(9)]
mom=lambda k:0 if k%2 else sp.sqrt(2*sp.pi)*sp.factorial2(k-1) if k else sp.sqrt(2*sp.pi)
assert all(sp.simplify(sp.integrate(x**k*w,(x,-sp.oo,sp.oo))-mom(k))==0 for k in range(7))
ip=lambda p,q:sum(c*mom(m[0]) for m,c in sp.Poly(sp.expand(p*q),x).terms())
for n in range(1,8): assert sp.expand(He[n+1]-x*He[n]+n*He[n-1])==0
for i in range(9):
    for j in range(9): assert sp.simplify(ip(He[i],He[j])-(sp.factorial(i)*sp.sqrt(2*sp.pi) if i==j else 0))==0
print('He recurrence n=1..7 and <He_i,He_j>=i! sqrt(2pi) delta, i,j<=8: ok')
# part (b) for another weight: w=1+x on [0,2]
ip2=lambda p,q:sp.integrate(sp.expand(p*q*(1+x)),(x,0,2))
P=[sp.Integer(1)];P.append(x-ip2(P[0],x)/ip2(P[0],P[0]))
for n in range(1,5): P.append(sp.expand((x-ip2(P[n],x*P[n])/ip2(P[n],P[n]))*P[n]-ip2(P[n],P[n])/ip2(P[n-1],P[n-1])*P[n-1]))
assert all(ip2(P[i],P[j])==0 for i in range(6) for j in range(i)) and all(sp.Poly(p,x).LC()==1 for p in P)
print('recurrence gives monic orthogonal set for w=1+x on [0,2], degree<=5: ok')
# quadrature: zeros of He_N, interpolatory weights
from math import factorial,sqrt,pi
for N in range(1,8):
    c=np.array(sp.Poly(He[N],x).all_coeffs(),float) ; X=np.sort(np.roots(c).real)
    V=np.vander(X,N,increasing=True).T; W=np.linalg.solve(V,[float(mom(k)) for k in range(N)])
    f=sp.lambdify(x,He[N-1],'numpy'); W2=sqrt(2*pi)*factorial(N-1)/(N*(f(X)*np.ones(N))**2)
    assert np.allclose(W,W2) and (W>0).all() and len(set(X.round(6)))==N
    assert all(np.isclose((W*X**k).sum(),float(mom(k)),rtol=1e-7,atol=1e-5*max(1,X.max()**k)) for k in range(2*N))
    d=float(mom(2*N))-(W*X**(2*N)).sum(); print(N,'error at x^(2N):',d,' N!sqrt(2pi)=',factorial(N)*sqrt(2*pi)); assert np.isclose(d,factorial(N)*sqrt(2*pi),rtol=1e-5)
