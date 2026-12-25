"""Counts similarity classes with minimal polynomial X^7-4X^3 and tests SNF classification."""
import itertools, random
from sympy import *
from sympy.matrices.normalforms import smith_normal_form
X=symbols('X'); m=Poly(X**7-4*X**3,X)
print('factors over Q:',factor_list(m.as_expr()))
irr=[(Poly(X,X),3),(Poly(X**2-2,X),1),(Poly(X**2+2,X),1)]
divs=[]
for e in itertools.product(range(4),range(2),range(2)):
    if sum(e): divs.append(prod([p**k for (p,_),k in zip(irr,e)],start=Poly(1,X)))
# route 1: chains d1|...|dk=m with total degree 10
def chains(last,left):
    if left==0: yield []; return
    for d in divs:
        if d.degree()<=left and rem(last,d).is_zero:
            for c in chains(d,left-d.degree()): yield [d]+c
C=[[m]+c for c in chains(m,3)]
print('invariant factor chains in M_10(Q):',len(C))
for c in C: print('  ',[factor(p.as_expr()) for p in c])
def comp(p):
    n=p.degree(); a=p.all_coeffs()[::-1]
    return Matrix(n,n,lambda i,j:(1 if i==j+1 else 0)-(a[i] if j==n-1 else 0))
def ev(p,A):
    R=zeros(A.rows)
    for c in p.all_coeffs(): R=R*A+c*eye(A.rows)
    return R
sig=set()
for c in C:
    A=diag(*[comp(p) for p in c]); assert A.shape==(10,10)
    assert ev(m,A)==zeros(10)
    for p,_ in irr: assert ev(quo(m,p),A)!=zeros(10)   # m is really minimal
    assert A.det()==0                                  # never in GL_10
    sig.add(tuple(ev(p**j,A).rank() for p,_ in irr for j in (1,2,3)))
assert len(sig)==len(C)==5
# route 2: elementary divisors
def parts(n,k):
    if n==0: yield (); return
    for i in range(min(n,k),0,-1):
        for r in parts(n-i,i): yield (i,)+r
cnt=sum(1 for a in range(1,6) for b in range(1,6) if 10-2*a-2*b>0 for q in parts(10-2*a-2*b,3) if q[0]==3)
print('elementary divisor count:',cnt); assert cnt==5
# SNF classification: Z^3/K for random relations; compare |hom(Z^3/K, Z/q)| with prod gcd(d_i,q)
random.seed(1)
for _ in range(15):
    M=Matrix(4,3,lambda i,j:random.randint(-6,6))
    D=smith_normal_form(M,domain=ZZ); d=[abs(D[i,i]) for i in range(3)]
    assert all((d[i+1]%d[i]==0) if d[i] else d[i+1]==0 for i in range(2))
    for q in range(2,8):
        h=sum(all(sum(M[i,j]*v[j] for j in range(3))%q==0 for i in range(4)) for v in itertools.product(range(q),repeat=3))
        assert h==prod([gcd(x,q) for x in d])
print('SNF quotient test ok; GL_10(Q) count = 0, M_10(Q) count = 5')
