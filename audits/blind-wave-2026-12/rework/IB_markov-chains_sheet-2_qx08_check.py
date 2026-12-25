from fractions import Fraction as Fr
from itertools import permutations
import sympy as sp, random
S=list(permutations(range(3)))
def chain(a,rule):
    M=sp.zeros(6)
    for s in S:
        for pos in range(3):
            l=list(s); b=l.pop(pos); l.insert(max(pos-1,0) if rule=='T' else 0,b)
            M[S.index(s),S.index(tuple(l))]+=a[b]
    return M
def stat(M):
    n=(M.T-sp.eye(6)).nullspace(); assert len(n)==1
    return n[0]/sum(n[0])
def cost(pi,a): return sum(pi[r]*sum((i+1)*a[s[i]] for i in range(3)) for r,s in enumerate(S))
random.seed(1)
tests=[(1,1,1),(1,1,5),(5,5,1),(1,2,3),(1,1,100)]+[tuple(random.randint(1,40) for _ in range(3)) for _ in range(25)]
for t in tests:
    a=[sp.Rational(v,sum(t)) for v in t]
    T=chain(a,'T'); p=stat(T); F=chain(a,'F'); q=stat(F)
    w=[a[s[0]]**2*a[s[1]] for s in S]
    assert all(sp.simplify(p[r]-w[r]/sum(w))==0 for r in range(6))
    assert all(p[r]*T[r,c]==p[c]*T[c,r] for r in range(6) for c in range(6))
    cT,cF=cost(p,a),cost(q,a)
    assert cF==1+sum(2*a[i]*a[j]/(a[i]+a[j]) for i in range(3) for j in range(i))
    for i in range(3):
        for j in range(3):
            if i!=j:
                P=sum(p[r] for r,s in enumerate(S) if s.index(i)<s.index(j))
                assert a[j]*P+a[i]*(1-P)<=2*a[i]*a[j]/(a[i]+a[j])
                if a[i]>a[j]: assert P/(1-P)>a[i]/a[j]
    assert (cT<cF) if len(set(t))>1 else cT==cF==2
    if t in tests[:5]: print(t,'transposition',cT,'move-to-front',cF)
print('PASS',len(tests),'exact cases; equality only for equal alphas')
