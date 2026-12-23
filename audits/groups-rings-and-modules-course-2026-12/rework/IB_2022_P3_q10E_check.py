"""Blind-audit check for IB/2022/P3/q10E (exact integer arithmetic, stdlib only)."""
from itertools import combinations, product
from math import gcd
import random

def det(M):
    if not M: return 1
    return sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M)) if M[0][j])

def fitting(A):
    n=len(A); out=[]
    for k in range(1,n+1):
        g=0
        for r in combinations(range(n),k):
            for c in combinations(range(n),k):
                g=gcd(g,det([[A[i][j] for j in c] for i in r]))
        out.append(g)
    return out

def diagonalise(A):
    """The algorithm of the proof, over Z; returns P,D,Q with PAQ=D."""
    m,n=len(A),len(A[0]); D=[r[:] for r in A]
    P=[[int(i==j) for j in range(m)] for i in range(m)]
    Q=[[int(i==j) for j in range(n)] for i in range(n)]
    def rs(i,j):
        for M in (D,P): M[i],M[j]=M[j],M[i]
    def cs(i,j):
        for M in (D,Q):
            for r in M: r[i],r[j]=r[j],r[i]
    def ra(i,j,q):
        for M in (D,P): M[i]=[a-q*b for a,b in zip(M[i],M[j])]
    def ca(i,j,q):
        for M in (D,Q):
            for r in M: r[i]-=q*r[j]
    for t in range(min(m,n)):
        while True:
            nz=[(abs(D[i][j]),i,j) for i in range(t,m) for j in range(t,n) if D[i][j]]
            if not nz: break
            _,i,j=min(nz); rs(t,i); cs(t,j)
            for i in range(t+1,m): ra(i,t,D[i][t]//D[t][t])
            for j in range(t+1,n): ca(j,t,D[t][j]//D[t][t])
            if all(D[i][t]==0 for i in range(t+1,m)) and all(D[t][j]==0 for j in range(t+1,n)): break
    return P,D,Q

def mul(X,Y): return [[sum(a*b for a,b in zip(r,c)) for c in zip(*Y)] for r in X]

def coset_orders(A):
    """Brute force: element orders in Z^n/M, membership via adjugate (v in M iff v adj(A) = 0 mod det)."""
    n=len(A); d=det(A); N=abs(d)
    adj=[[(-1)**(i+j)*det([[A[r][c] for c in range(n) if c!=i] for r in range(n) if r!=j]) for j in range(n)] for i in range(n)]
    key=lambda v: tuple(sum(v[i]*adj[i][j] for i in range(n))%N for j in range(n))
    reps={}
    for v in product(range(N),repeat=n): reps.setdefault(key(v),v)
    orders=[]
    for v in reps.values():
        k=1
        while any(key([k*x for x in v])): k+=1
        orders.append(k)
    return sorted(orders)

A1=[[5,0,4],[0,1,2],[2,0,0]]; A2=[[7,2,-1],[6,2,0],[1,0,3]]
for name,A,f,o in (("A1",A1,[1,1,8],[1,2,4,4,8,8,8,8]),("A2",A2,[1,2,8],[1,2,2,2,4,4,4,4])):
    print(name,"det",det(A),"gcds of k-minors",fitting(A),"element orders",coset_orders(A))
    assert fitting(A)==f and coset_orders(A)==o
random.seed(1)
for _ in range(400):
    m,n=random.randint(1,4),random.randint(1,4)
    A=[[random.randint(-6,6) for _ in range(n)] for _ in range(m)]
    P,D,Q=diagonalise(A)
    assert mul(mul(P,A),Q)==D and abs(det(P))==1 and abs(det(Q))==1
    assert all(D[i][j]==0 for i in range(m) for j in range(n) if i!=j)
c=0
for _ in range(300):
    n=random.randint(1,3); A=[[random.randint(-2,2) for _ in range(n)] for _ in range(n)]
    if 0<abs(det(A))<=12: assert len(coset_orders(A))==abs(det(A)); c+=1
print("400 random diagonalisations PAQ=D verified; |G|=|det A| verified by coset count for",c,"random matrices")
print("ALL CHECKS PASSED")
