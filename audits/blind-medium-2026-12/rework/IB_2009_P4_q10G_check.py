import numpy as np, sympy as sp, itertools
A=sp.Matrix([[3,2,1],[2,6,4],[1,4,5]]); x,y,z=sp.symbols('x y z'); v=sp.Matrix([x,y,z])
assert sp.expand((v.T*A*v)[0]-(3*x**2+6*y**2+5*z**2+4*x*y+2*x*z+8*y*z))==0
print("minors",[A[:k,:k].det() for k in (1,2,3)]); e=np.linalg.eigvalsh(np.array(A,float)); print("eigenvalues",e,"max radius",e[0]**-.5)
rng=np.random.default_rng(0)
def inertia(M):
    w=np.linalg.eigvalsh(M); tol=1e-8*max(1,abs(w).max()); return (int((w>tol).sum()),int((w<-tol).sum()))
for n in range(1,6):
    cl=set(); bd=set()
    for s in itertools.product([1,-1,0],repeat=n):
        D=np.diag(np.array(s,float)); i=inertia(D); cl.add(i)
        for _ in range(2):
            P=rng.normal(size=(n,n))
            if np.linalg.cond(P)<1e3: assert inertia(P.T@D@P)==i
        # bounded for all t iff no nonzero null vector: 0 entry, or a +/- pair
        if not (0 in s or (1 in s and -1 in s)): bd.add(i)
    assert len(cl)==(n+1)*(n+2)//2 and len(bd)==2
    print(n,"classes",len(cl),"bounded",len(bd))
d=rng.normal(size=(200000,3)); d/=np.linalg.norm(d,axis=1)[:,None]; q=np.einsum('ij,jk,ik->i',d,np.array(A,float),d)
print("sampled min of form on sphere",q.min(),"-> sampled max radius",q.min()**-.5); assert q.min()>0
