import numpy as np
from scipy.optimize import linprog
A=np.array([[0,1,-1,0],[-1,0,1,2],[1,-1,0,1],[0,-2,-1,0]],float)
assert (A==-A.T).all() and (A[3]<=A[0]).all()
def opt(M,c,v=None):  # maximiser on rows of M; variables p,(w)
    m,n=M.shape
    if v is None:
        r=linprog(np.r_[np.zeros(m),-1],np.c_[-M.T,np.ones(n)],np.zeros(n),[np.r_[np.ones(m),0]],[1],[(0,None)]*m+[(None,None)])
        return -r.fun
    return linprog(c,-M.T,-v*np.ones(n),[np.ones(m)],[1]).fun
for nm,M in(('I',A),('II',-A.T)):
    v=opt(M,None); I=np.eye(4)
    print(nm,'value',round(v,9),'range of each p_i over optimal set',[(round(opt(M,c,v),6),round(-opt(M,-c,v),6)) for c in I])
p=np.array([1,1,1,0])/3; print('A^T p',A.T@p,'A q',A@p)
# (c) on random games: some optimal p has zero on a dominated row
rng=np.random.default_rng(0)
for _ in range(200):
    M=rng.integers(-3,4,(4,4)).astype(float); M[0]=M[1]-rng.integers(0,2,4)
    v=opt(M,None); assert opt(M,np.eye(4)[0],v-1e-9)<1e-6
print('(c) verified on 200 random games')
