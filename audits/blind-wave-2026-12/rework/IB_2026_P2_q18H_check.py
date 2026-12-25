from sympy import Matrix,Rational as R,eye,ones,zeros
from sympy.polys.matrices import DomainMatrix
from sympy import QQ
S=[(a,b) for a in range(8) for b in range(8)]; ix={s:i for i,s in enumerate(S)}
def chain(w):
    P=zeros(64,64)
    for (a,b) in S:
        for c in range(8):
            if c!=a: P[ix[a,b],ix[c,b]]+=R(w[c],2*(sum(w)-w[a]))
            if c!=b: P[ix[a,b],ix[a,c]]+=R(w[c],2*(sum(w)-w[b]))
    assert all(sum(P[i,:])==1 for i in range(64)); return P
def solve(A,b): return (DomainMatrix.from_Matrix(A).convert_to(QQ).lu_solve(DomainMatrix.from_Matrix(b).convert_to(QQ))).to_Matrix()
def visits(P,start,f):
    """expected sum of f over times 1..T-1 (T=return to start), first-step analysis, no use of pi"""
    k=ix[start]; o=[i for i in range(64) if i!=k]
    Q=P.extract(o,o); h=solve(eye(63)-Q,Matrix([f(S[i]) for i in o])); return (P.extract([k],o)*h)[0],dict(zip([S[i] for i in o],h))
P=chain([1]*8)
a=1+visits(P,(6,0),lambda s:1)[0]; b=visits(P,(6,0),lambda s:int(s[0]%2 and s[1]%2))[0]
c=visits(P,(6,7),lambda s:1)[1][6,0]
P2=chain([1]*6+[2,2])
assert P2[ix[6,0],ix[7,0]]==R(1,2)*R(2,8) and P2[ix[0,0],ix[7,0]]==R(1,2)*R(2,9)
d=visits(P2,(0,0),lambda s:int(s==(6,7)))[0]
print('a,b,c,d =',a,b,c,d); assert (a,b,c,d)==(64,16,63,R(256,81)); print('PASS')
