import sympy as sp, random
from sympy import Rational as R
p,q=sp.symbols('p q',positive=True)
def stat(P):
    n=P.shape[0]; return ((P.T-sp.eye(n))).nullspace()
def db(P,v): return all(sp.simplify(v[i]*P[i,j]-v[j]*P[j,i])==0 for i in range(P.shape[0]) for j in range(P.shape[0]))
A=sp.Matrix([[p,1-p],[q,1-q]]); ns=stat(A); assert len(ns)==1 and db(A,ns[0]); print('a',(ns[0]/sum(ns[0])).applyfunc(sp.simplify).T)
for a in range(0,11):
    x=R(a,10); B=sp.Matrix([[0,x,1-x],[1-x,0,x],[x,1-x,0]]); ns=stat(B)
    assert len(ns)==1 and ns[0]==sp.Matrix([ns[0][0]]*3) and db(B,ns[0])==(x==R(1,2))
print('b: uniform only; reversible iff p=1/2')
random.seed(1)
for _ in range(60):   # tridiagonal, zeros allowed
    N=random.randint(1,5); P=sp.zeros(N+1,N+1)
    for i in range(N+1):
        js=[j for j in (i-1,i,i+1) if 0<=j<=N]; w=[random.choice([0,0,1,2,3]) for _ in js]
        if sum(w)==0: w[random.randrange(len(w))]=1
        for j,c in zip(js,w): P[i,j]=R(c,sum(w))
    ns=stat(P); assert ns and all(db(P,v) for v in ns)
print('c: every invariant vector of 60 random tridiagonal matrices is in detailed balance')
for pv in (R(1,10),R(1,3),R(49,100)):
    r=pv/(1-pv); pi=lambda i:(1-2*pv)/(2*(1-pv)) if i==0 else (1-2*pv)/(2*(1-pv)**2)*r**(i-1)
    assert pi(0)==pi(1)*(1-pv) and all(pi(i)*pv==pi(i+1)*(1-pv) for i in range(1,30))
    k=sp.symbols('k',integer=True,nonnegative=True); assert sp.simplify(pi(0)+sp.summation(pi(1)*r**k,(k,0,sp.oo))-1)==0
print('d: pi normalised and in detailed balance for p<1/2')
print('ALL PASS')
