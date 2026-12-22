import sympy as sp, numpy as np, itertools
from fractions import Fraction as Fr
x,y,z=sp.symbols('x y z',real=True); a,b,c,hb,m=sp.symbols('a b c hbar m',positive=True)
n=sp.symbols('n1:4',integer=True,positive=True)
psi=sp.sin(n[0]*sp.pi*x/a)*sp.sin(n[1]*sp.pi*y/b)*sp.sin(n[2]*sp.pi*z/c)
E=hb**2*sp.pi**2/(2*m)*(n[0]**2/a**2+n[1]**2/b**2+n[2]**2/c**2)
assert sp.simplify(-hb**2/(2*m)*sum(sp.diff(psi,t,2) for t in (x,y,z))-E*psi)==0
for t,L in ((x,a),(y,b),(z,c)): assert psi.subs(t,0)==0 and sp.simplify(psi.subs(t,L))==0
# exact level counting (units hbar^2 pi^2/2m), squares of sides rational
def levels(A,B,C,N=7):
    d={}
    for t in itertools.product(range(1,N),repeat=3):
        d.setdefault(Fr(t[0]**2)/A+Fr(t[1]**2)/B+Fr(t[2]**2)/C,[]).append(t)
    return sorted(d.items())
rng=np.random.default_rng(0)
for _ in range(60):
    A,B,C=sorted(int(v) for v in rng.choice(np.arange(1,60),3,replace=False))
    l=levels(A,B,C); assert l[0][1]==[(1,1,1)] and l[1][1]==[(1,1,2)]
    l=levels(A,B,B); assert l[0][1]==[(1,1,1)] and sorted(l[1][1])==[(1,1,2),(1,2,1)]
    assert l[1][0]==Fr(1,A)+Fr(5,B)
# higher levels may be accidentally degenerate even when a<b<c, e.g. sides 1,2,3
assert any(len(v)>1 for _,v in levels(1,4,9))
# independent finite-difference spectrum (hbar=m=1)
def d1(L,N=400):
    h=L/N; return np.linalg.eigvalsh((2*np.eye(N-1)-np.eye(N-1,k=1)-np.eye(N-1,k=-1))/(2*h*h))[:6]
def low(p,q,r): return np.sort((d1(p)[:,None,None]+d1(q)[None,:,None]+d1(r)[None,None,:]).ravel())[:4]
u=np.pi**2/2
w=low(1,1.3,1.7); assert np.allclose(w[:2],[u*(1+1/1.69+1/2.89),u*(1+1/1.69+4/2.89)],rtol=1e-4) and w[2]-w[1]>.1 and w[1]-w[0]>.1
w=low(1,1.3,1.3); assert np.isclose(w[1],u*(1+5/1.69),rtol=1e-4) and abs(w[2]-w[1])<1e-8 and w[3]-w[2]>.1 and w[1]-w[0]>.1
print("PASS IB/2025/P4/q4C: eigenpairs; degeneracies 1,1 (a<b<c) and 1,2 (a<b=c)")
