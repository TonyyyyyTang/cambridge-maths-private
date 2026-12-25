import numpy as np
f=lambda x:(x+np.sin(x)+1/(x+1))/3
rng=np.random.default_rng(1)
# self-map and Lipschitz constant, from the function itself (difference quotients)
x=np.concatenate([np.linspace(0,50,400001),rng.uniform(0,1e4,400000)])
assert f(x).min()>=0
a=rng.uniform(0,60,10**6); b=a+rng.uniform(1e-3,5,10**6)
q=(f(b)-f(a))/(b-a)
print("difference quotients lie in [%.4f, %.4f]; bounds -1/3, 2/3"%(q.min(),q.max()))
assert q.min()>=-1/3-1e-9 and q.max()<=2/3+1e-9
# exactly one sign change of f(x)-x, and iteration from far apart starts
g=np.linspace(0,50,500001); h=f(g)-g
assert (np.sign(h[1:])!=np.sign(h[:-1])).sum()==1
ends=[]
for s in (0.,1.,37.,1e4):
    for _ in range(200): s=f(s)
    ends.append(s)
print("limits of iterates:",ends); assert np.ptp(ends)<1e-12
# example: S(x,y)=(2y,0): S not a contraction, S^2=0
S=np.array([[0,2],[0,0]]); assert np.linalg.norm(S@[0,1])==2 and not (S@S).any()
print("OK")
