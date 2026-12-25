import sympy as sp, random
random.seed(2)
def dimker(rows): return sp.Matrix(rows).shape[1]-sp.Matrix(rows).rank()
for n in range(1,5):            # n=dim U, m=dim V, alpha is m x n
  for m in range(1,5):
    for r in range(0,min(n,m)+1):
      while True:
        A=(sp.Matrix(m,r,lambda i,j:random.randint(-3,3))*sp.Matrix(r,n,lambda i,j:random.randint(-3,3))) if r else sp.zeros(m,n)
        if A.rank()==r: break
      # vec equations for B (n x m): row-major vec
      left=sp.kronecker_product(sp.eye(n),A.T)   # vec(BA)
      right=sp.kronecker_product(A,sp.eye(m))    # vec(AB)
      B=sp.Matrix(n,m,lambda i,j:random.randint(-5,5)); v=sp.Matrix(n*m,1,list(B))
      assert left*v==sp.Matrix(n*n,1,list(B*A)) and right*v==sp.Matrix(m*m,1,list(A*B))
      assert dimker(left)==(m-r)*n and dimker(right)==(n-r)*m
      # Phi(M^l(A)) inside M^r(A^T), equal dimensions
      At=A.T; right2=sp.kronecker_product(At,sp.eye(n))
      for w in left.nullspace():
        W=sp.Matrix(n,m,list(w)); assert At*W.T==sp.zeros(n,n)
      assert dimker(right2)==dimker(left)
print('dimensions and duality verified for all 1<=n,m<=4 and all ranks')
