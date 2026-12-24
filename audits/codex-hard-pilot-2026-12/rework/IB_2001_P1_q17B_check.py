import sympy as sp, numpy as np
A=sp.zeros(5)
for i in range(5): A[i,(i+1)%5]=A[(i+1)%5,i]=1
X=sp.Matrix(sp.symbols('x1:6'))
assert sp.expand((X.T*A*X)[0]-2*sum(X[i]*X[(i+1)%5] for i in range(5)))==0
print('det',A.det(),'rank',A.rank()); assert A.det()==2 and A.rank()==5
e=np.linalg.eigvalsh(np.array(A,dtype=float)); print('eigenvalues',e)
assert (e>0).sum()==3 and (e<0).sum()==2
U=sp.Matrix([[1,0,0,0,0],[0,0,1,0,0]]).T
assert (U.T*A*U).is_zero_matrix
# null-subspace construction on random congruent forms, and the subspace lemma
rng=np.random.default_rng(1)
for p in range(4):
  for q in range(4):
    for z in range(3):
      n=p+q+z
      if not n: continue
      G=rng.normal(size=(n,n)); D=np.diag([1.]*p+[-1.]*q+[0.]*z); F=G.T@D@G; Gi=np.linalg.inv(G)
      m=min(p,q); W=[Gi[:,i]+Gi[:,p+i] for i in range(m)]+[Gi[:,p+q+i] for i in range(z)]
      dim=n-((p+q)+abs(p-q))//2; assert len(W)==dim
      if W:
        W=np.array(W).T; assert np.linalg.matrix_rank(W)==dim and abs(W.T@F@W).max()<1e-7
      # Cauchy interlacing upper bound: any subspace of dim+1 restricts to a nonzero form
      if dim<n:
        for _ in range(20):
          S=rng.normal(size=(n,dim+1)); assert abs(S.T@F@S).max()>1e-9
print('all passed')
