import sympy as sp, random
from sympy import Rational as R, eye, Matrix
random.seed(3)
def rnd(n):
    M=[]
    for _ in range(n):
        w=[random.randint(1,9) for _ in range(n)]; s=sum(w); M.append([R(a,s) for a in w])
    return Matrix(M)
def inv(P):
    n=P.rows; A=(P.T-eye(n)).col_join(Matrix([[1]*n])); return list(A.gauss_jordan_solve(Matrix([0]*n+[1]))[0])
def before(P,s,a,b):   # P_s(T_a<T_b)
    n=P.rows; o=[k for k in range(n) if k not in(a,b)]
    h=(eye(len(o))-P.extract(o,o)).LUsolve(P.extract(o,[a]))
    return P[s,a]+(P.extract([s],o)*h)[0]
def lawN(P,i,j,K):     # chain with i killed, excursion by excursion, independent of alpha formula
    n=P.rows; o=[k for k in range(n) if k!=i]; m=len(o); J=o.index(j)
    z=sp.symbols('z'); S=P.extract(o,o).copy()
    for r in range(m): S[r,J]*=z
    ex=P.extract(o,[i]); first=P.extract([i],o).copy(); first[0,J]*=z
    g=sp.cancel(P[i,i]+(first*(eye(m)-S).LUsolve(ex))[0]); 
    ser=sp.series(g,z,0,K).removeO(); return [ser.coeff(z,k) for k in range(K)], sp.diff(g,z).subs(z,1)
for t in range(5):
    P=rnd(4); pi=inv(P); i,j=0,1; a=before(P,i,j,i); b=before(P,j,i,j)
    law,EN=lawN(P,i,j,5)
    assert sp.simplify(a/b-pi[j]/pi[i])==0 and sp.simplify(EN-pi[j]/pi[i])==0
    assert all(sp.simplify(law[k]-(1-a if k==0 else a*b*(1-b)**(k-1)))==0 for k in range(5))
print("general: E N = a/b = pi_j/pi_i and the law of N, exact, 5 random chains")
# doubly stochastic but nonsymmetric chain: pi uniform -> symmetric states
for t in range(3):
    perms=[random.sample(range(4),4) for _ in range(4)]+[[1,2,3,0]]; w=[random.randint(1,5) for _ in perms]; s=sum(w)
    P=sp.zeros(4)
    for pm,c in zip(perms,w):
        for r in range(4): P[r,pm[r]]+=R(c,s)
    a=before(P,0,1,0); b=before(P,1,0,1); law,EN=lawN(P,0,1,5)
    assert a==b and EN==1 and all(sp.simplify(law[k]-(1-a if k==0 else a**2*(1-a)**(k-1)))==0 for k in range(5)); print("alpha",a,"law",law)
# transient symmetric pair: two states, each goes to other w.p. 1/3, itself 1/3, cemetery 1/3
al=R(1,3); EN=al/(al+R(1,3)); direct=sum(al*R(1,3)**k for k in range(60)); print("transient example E N =",EN,float(direct))
