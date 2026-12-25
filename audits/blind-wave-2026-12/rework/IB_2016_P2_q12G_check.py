import numpy as np, sympy as sp
rng=np.random.default_rng(2);I=np.eye(4);inv=np.linalg.inv;op=lambda A:np.linalg.norm(A,2)
f=lambda X:inv(I-X)
for _ in range(200):
    A,B=rng.normal(size=(3,4)),rng.normal(size=(4,5));assert op(A@B)<=op(A)*op(B)*(1+1e-12)
    X=rng.normal(size=(4,4));X*=.7/op(X)
    S=sum(np.linalg.matrix_power(X,k) for k in range(60));assert op(S-f(X))<=.7**60/.3*1.01+1e-12
    X=rng.normal(size=(4,4));H=rng.normal(size=(4,4));H*=.99/op(f(X))/op(H)
    assert np.linalg.svd(I-X-H)[1].min()>0                    # ball radius 1/||(I-X)^-1|| in U
# exact: d/ds,d^2/dsdt of f(sH+tK) at 0 for general 2x2 symbolic matrices
s,t=sp.symbols('s t');H=sp.Matrix(2,2,sp.symbols('h1:5'));K=sp.Matrix(2,2,sp.symbols('k1:5'))
F=(sp.eye(2)-s*H-t*K).inv(method='ADJ')
z={s:0,t:0}
assert (F.diff(s).subs(z)-H).applyfunc(sp.simplify)==sp.zeros(2)
assert (F.diff(s).diff(t).subs(z)-H*K-K*H).applyfunc(sp.simplify)==sp.zeros(2)
# Frechet remainders and derivative at general X
H=rng.normal(size=(4,4));H/=op(H);K=rng.normal(size=(4,4));K/=op(K);X=rng.normal(size=(4,4))
for e in (1e-2,1e-3):
    r=[op(f(e*H)-I-e*H)/e**2, op(f(e*K)@H@f(e*K)-H-e*(K@H+H@K))/e**2, op(f(X+e*H)-f(X)-e*f(X)@H@f(X))/e**2, op(f(e*H)-I-e*H-e*e*H@H)/e**3]
    print(e,np.round(r,3))
print("OK")
