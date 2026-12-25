import numpy as np, sympy as sp
from math import factorial,exp
rng=np.random.default_rng(0); op=lambda M:np.linalg.norm(M,2)
def S(A,N):
    s=np.zeros_like(A,dtype=float);t=np.eye(len(A))
    for r in range(N+1): s=s+t; t=t@A/(r+1)
    return s
E=lambda A:S(A,80)
for _ in range(20):
    A=rng.normal(size=(4,4));a=op(A)
    for N in(2,5,10):
        assert op(E(A)-S(A,N))<=sum(a**r/factorial(r) for r in range(N+1,90))*(1+1e-9)+1e-10
    B=.3*A@A-A+.5*np.eye(4); b=op(B)
    assert op(E(A+B)-E(A)@E(B))<1e-8*exp(a+b)
    for N in(3,8):
        s=lambda x:sum(x**r/factorial(r) for r in range(N+1))
        assert op(S(A,N)@S(B,N)-S(A+B,N))<=(s(a)*s(b)-s(a+b))*(1+1e-9)
A=sp.Matrix([[0,1],[0,0]]);B=A.T
print("exp A exp B =",A.exp()*B.exp()," exp B exp A =",B.exp()*A.exp()," exp(A+B) =",(A+B).exp().applyfunc(sp.simplify))
assert A.exp()*B.exp()==sp.Matrix([[2,1],[1,1]]) and B.exp()*A.exp()==sp.Matrix([[1,1],[1,2]])
assert ((A+B).exp()-sp.Matrix([[sp.cosh(1),sp.sinh(1)],[sp.sinh(1),sp.cosh(1)]])).applyfunc(lambda e:sp.simplify(e.rewrite(sp.exp)))==sp.zeros(2)
A=rng.normal(size=(3,3));B=rng.normal(size=(3,3));C=A@B-B@A
print("t^-2 defect minus C/2:",[op((E(t*A)@E(t*B)-E(t*(A+B)))/t**2-C/2) for t in(1e-2,1e-3)])
print("t^-3 defect of exp(t(A+B)+t^2C/2):",[op(E(t*A)@E(t*B)-E(t*(A+B)+t*t*C/2))/t**3 for t in(4e-2,2e-2,1e-2)])
# non-commuting real 4x4 pair for which the identity nevertheless holds
K=np.array([[0,-1],[1,0.]]);Z=np.zeros((2,2));I=np.eye(2);w=2*np.pi
A=np.block([[Z,Z],[Z,w*K]]);B=np.block([[Z,I],[Z,w*K]])
print("|AB-BA|",op(A@B-B@A),"|expA expB-exp(A+B)|",op(E(A)@E(B)-E(A+B)))
assert op(A@B-B@A)>1 and op(E(A)@E(B)-E(A+B))<1e-8
print("ALL OK")
