import sympy as sp, random
for r in range(1,5):
    l=sp.symbols('l1:%d'%(r+1)); M=sp.Matrix(r,r,lambda i,j:l[i]**(j+1))
    d=sp.prod(l)*sp.prod([l[j]-l[i] for i in range(r) for j in range(i+1,r)])
    assert sp.expand(M.det()-d)==0
print("det Lambda = prod l_i prod_{i<j}(l_j-l_i), r<=4: ok (nonzero for distinct nonzero)")
for n in range(1,5):
    l=sp.symbols('l1:%d'%(n+1)); G=sp.groebner([sum(a**k for a in l) for k in range(1,n+1)],*l,order='grevlex')
    assert all(G.contains(a**n) for a in l)
print("power sums p_1..p_n=0 force l_i^n=0, n<=4: ok")
random.seed(1)
for n in range(2,6):
    N=sp.Matrix(n,n,lambda i,j: random.randint(-3,3) if j>i else 0)
    L=sp.Matrix(n,n,lambda i,j: 1 if i==j else (random.randint(-2,2) if i>j else 0)); A=L*N*L.inv()
    assert all((A**k).trace()==0 for k in range(1,n+1)) and A**n==sp.zeros(n)
    B=sp.Matrix(n,n,lambda i,j: random.randint(-3,3)); assert (L*B*L.inv()).trace()==B.trace()
    C=sp.Matrix(n,n,lambda i,j: int((i+1)%n==j))
    assert all((C**k).trace()==0 for k in range(1,n)) and (C**n).trace()==n
print("nilpotent samples, trace invariance ok; cyclic permutation shows k=n is needed")
