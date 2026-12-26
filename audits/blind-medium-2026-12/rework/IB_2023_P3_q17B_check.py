import sympy as sp, numpy as np
x=sp.symbols('x')
def test(nodes,w,A,B):
    """return n, max exact degree, largest k with Q orth to P_k (-1 if none), weights"""
    n=len(nodes)-1; I=lambda p:sp.integrate(sp.expand(p*w),(x,A,B))
    a=[I(sp.prod([(x-t)/(s-t) for t in nodes if t!=s])) for s in nodes]
    ex=lambda d: sp.simplify(I(x**d)-sum(c*s**d for c,s in zip(a,nodes)))==0
    d=0
    while ex(d+1): d+=1
    Q=sp.prod([x-s for s in nodes]); k=-1
    while sp.simplify(I(Q*x**(k+1)))==0: k+=1
    return n,d,k,[sp.nsimplify(sp.simplify(c)) for c in a]
r=sp.Rational; s=sp.sqrt
cases=[([-1,0,1],1,-1,1),([-1,1],1,-1,1),([-1/s(3),1/s(3)],1,-1,1),([-s(r(3,5)),0,s(r(3,5))],1,-1,1),
 ([-1,r(1,3)],1,-1,1),([0,r(1,3),1],1,0,1),([r(2,3)],x,0,1),([r(1,2)],x,0,1),([-1,0,r(1,4)],1,-1,1),
 ([(6-s(6))/10,(6+s(6))/10],x,0,1)]
for c in cases:
    n,d,k,a=test(*c); print(c,'n',n,'exact deg',d,'k',k,'weights',a)
    assert d==n+1+k and d<=2*n+1
    if d>=2*n: assert all(float(t)>0 for t in a)
# (d) positive (Gauss) rules on nonsmooth f=|x-.3|^(1/2)
f=lambda t:np.sqrt(abs(t-.3)); ex=2/3*(.7**1.5+1.3**1.5)
E=[]
for n in (4,16,64,256):
    t,a=np.polynomial.legendre.leggauss(n+1); assert (a>0).all(); E.append(abs(a@f(t)-ex))
print('convergence',E); assert E[-1]<1e-3
print('PASS')
