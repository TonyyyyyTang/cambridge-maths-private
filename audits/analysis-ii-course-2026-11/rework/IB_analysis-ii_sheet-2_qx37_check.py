import numpy as np
rng=np.random.default_rng(2)
# (a) on R^3 with l1 and linf: c|x|_1<=|x|_inf<=C|x|_1, c=1/3, C=1 -> r=1/C, R=1/c
n1=lambda v: abs(v).sum(-1); ni=lambda v: abs(v).max(-1)
v=rng.uniform(-4,4,(200000,3)); c,C=1/3,1
assert np.all(c*n1(v)<=ni(v)+1e-12) and np.all(ni(v)<=C*n1(v)+1e-12)
assert np.all(ni(v[n1(v)<1/C])<1) and np.all(n1(v[ni(v)<1])<1/c)
# (c) norm axioms for |x|+|phi(x)|, phi arbitrary linear
p=np.array([5.,-7.,11.]); N=lambda v: n1(v)+abs(v@p)
u,w=v[:100000],v[100000:]
assert np.all(N(u+w)<=N(u)+N(w)+1e-9) and np.allclose(N(-2.5*u),2.5*N(u)) and N(v).min()>0
# (b),(d) finitely supported sequences, sup norm, phi(e_n)=n: ratio 1+n unbounded;
# e_n/n -> 0 in the old norm but has new norm > 1
for n in (1,10,100,1000):
    e=np.zeros(n); e[-1]=1; phi=np.arange(1,n+1)
    new=lambda z: abs(z).max()+abs(z@phi)
    assert new(e)/abs(e).max()==1+n
    assert abs(e/n).max()<=1/n and new(e/n)>1
print("PASS: ball constants, norm axioms, unbounded ratio 1+n for phi(e_n)=n")
