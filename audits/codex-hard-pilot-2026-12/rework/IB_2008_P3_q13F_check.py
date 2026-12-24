import sympy as sp, numpy as np
# exact: Taylor coefficients of det along lines, compared with claimed D and D^2
t,s=sp.symbols('t s')
for n in (1,2,3,4):
    rng=np.random.default_rng(n)
    M=lambda: sp.Matrix(n,n,[int(v) for v in rng.integers(-4,5,n*n)])
    H,K,A=M(),M(),M()
    while A.det()==0: A=M()
    assert sp.diff((sp.eye(n)+t*H).det(),t).subs(t,0)==H.trace()
    assert sp.simplify(sp.diff((A+t*H).det(),t).subs(t,0)-A.det()*(A.inv()*H).trace())==0
    mixed=sp.diff(sp.expand((sp.eye(n)+t*H+s*K).det()),t,s).subs({t:0,s:0})
    assert mixed==H.trace()*K.trace()-(H*K).trace()
# Frechet remainder of Df at I: sup over H is a dual norm (Frobenius); must be O(|K|^2)
rng=np.random.default_rng(0); n=4; K0=rng.normal(size=(n,n)); K0/=np.linalg.norm(K0)
r=[]
for e in (1e-1,1e-2,1e-3):
    K=e*K0; B=np.eye(n)+K
    G=np.linalg.det(B)*np.linalg.inv(B).T            # gradient of det at I+K
    L=np.eye(n)+np.trace(K)*np.eye(n)-K.T            # claimed linearisation
    r.append(np.linalg.norm(G-L)/e**2)
print("remainder/|K|^2:",r); assert max(r)<10
print("PASS")
