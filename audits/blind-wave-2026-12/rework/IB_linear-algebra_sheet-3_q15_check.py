import sympy as sp
from sympy.utilities.iterables import partitions
from itertools import product
x=sp.symbols('x')
# independent enumeration: ALL Jordan types of size 5 with eigenvalues in {0,1,-1}, test A^4=A^2!=A by matrix arithmetic
def parts(n):
    return [tuple(sorted([k for k,m in p.items() for _ in range(m)],reverse=True)) for p in partitions(n)] if n else [()]
minp={};nd=[]
for m in range(6):
  for p in range(6-m):
    q=5-m-p
    for P0,P1,P2 in product(parts(m),parts(p),parts(q)):
        B=[sp.jordan_cell(0,k) if False else sp.Matrix(k,k,lambda i,j:l if i==j else (1 if j==i+1 else 0)) for l,P in ((0,P0),(1,P1),(-1,P2)) for k in P]
        A=sp.diag(*B)
        if A**4!=A**2 or A**2==A: continue
        # minimal polynomial by linear dependence of powers
        for d in range(1,6):
            M=sp.Matrix.hstack(*[(A**i).reshape(25,1) for i in range(d+1)])
            N=M.nullspace()
            if N:
                v=N[0]/N[0][d]; mp=sp.factor(sum(v[i]*x**i for i in range(d+1)));break
        minp.setdefault(mp,0);minp[mp]+=1
        if any(k>1 for P in (P0,P1,P2) for k in P):
            nd.append((sp.factor(A.charpoly(x).as_expr()),P0,P1,P2))
print("minimal polynomials:",len(minp));[print("  ",k,v) for k,v in minp.items()]
cp={}
for c,a,b,e in nd: cp.setdefault(c,[]).append((a,b,e))
print("non-diagonalisable JNFs:",len(nd),"char polys:",len(cp))
for c,l in cp.items(): print("  ",c,l)
assert len(minp)==8 and len(nd)==13 and len(cp)==10
