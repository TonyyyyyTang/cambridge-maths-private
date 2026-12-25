from fractions import Fraction as Fr
import sympy as sp, random
def chain(k): # built from the story: i shoes at front in the morning
    P=sp.zeros(k+1)
    for i in range(k+1):
        for r1 in(0,1):       # 1 = returns by front
            w=1 if i>0 else 0; f=i-w+w*r1; b=k-f
            for r2 in(0,1):
                v=1 if b>0 else 0; P[i,f+v*r2]+=sp.Rational(1,4)
    return P
for k in range(1,9):
    P=chain(k); n=k+1
    A=(P.T-sp.eye(n)).col_join(sp.ones(1,n)); pi=A.solve(sp.zeros(n,1).col_join(sp.ones(1,1))) if False else (A.T*A).LUsolve(A.T*sp.zeros(n,1).col_join(sp.ones(1,1)))
    assert pi.T*P==pi.T and sum(pi)==1
    Q=P[:k,:k]; h=(sp.eye(k)-Q).LUsolve(sp.ones(k,1))
    assert pi[0]==sp.Rational(1,2*k+1) and all(pi[i]==sp.Rational(2,2*k+1) for i in range(1,n)) and h[0]==2*k*k
    pn=(sp.Matrix(P).evalf()**400)[0,0]; assert abs(pn-1/(2*k+1))<1e-2
    print(k,"pi0 =",pi[0],"(printed claim 1/%d)"%(2*k)," E hitting =",h[0])
random.seed(2)
def sim(k,N): # direct story simulation, no chain
    f=0;c=0
    for _ in range(N):
        c+=f==0
        if f: f-=random.random()<.5
        if k-f: f+=random.random()<.5
    return c/N
for k in(1,2,3): s=sim(k,400000); print("simulation k=%d barefoot mornings %.4f; 1/(2k+1)=%.4f, 1/2k=%.4f"%(k,s,1/(2*k+1),1/(2*k))); assert abs(s-1/(2*k+1))<.005
