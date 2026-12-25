import sympy as sp, numpy as np
n,N=sp.symbols('n N',integer=True,positive=True)
assert sp.simplify(sp.summation(sp.Rational(1,4)**n,(n,1,sp.oo))-sp.Rational(1,3))==0
T=sp.simplify(sp.summation(sp.Rational(1,4)**n,(n,N+1,sp.oo))); assert sp.simplify(T-4**(-N)/3)==0
print('||w||^2=1/3, ||w-sum_{m<=N}2^-m e_m||^2 =',T)
# independence: coordinates 1..M+1 of w,e_1..e_M
for M in range(1,9):
    A=sp.Matrix(M+1,M+1,lambda i,j: sp.Rational(1,2**(i+1)) if j==0 else int(i==j-1)); assert A.rank()==M+1
print('truncated coordinate matrices have full rank')
# norm equivalence bounds on R^4 with ||x||=max|Bx|+|x_1|
rng=np.random.default_rng(0); B=rng.normal(size=(4,4)); nm=lambda X:abs(X@B.T).max(1)+abs(X[:,0])
C=np.sqrt((nm(np.eye(4))**2).sum()); X=rng.normal(size=(200000,4)); r=nm(X)/np.linalg.norm(X,axis=1)
print('ratio in [%.3f, %.3f], proved upper constant %.3f'%(r.min(),r.max(),C)); assert 0<r.min() and r.max()<=C
print('ALL OK')
