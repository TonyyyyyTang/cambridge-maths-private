import sympy as sp
x=sp.symbols('x')
for n in range(0,8):
    B=[x**k/sp.factorial(k) for k in range(n+1)]
    e=lambda k,p: sp.diff(p,x,k).subs(x,0) if k else sp.sympify(p).subs(x,0)
    assert sp.Matrix(n+1,n+1,lambda i,j:e(i,B[j]))==sp.eye(n+1)
    assert all(e(k,b)==0 for k in (n+1,n+2) for b in B)
    # matrix of D: column j = coordinates e_i(D b_j)
    M=sp.Matrix(n+1,n+1,lambda i,j:e(i,sp.diff(B[j],x)))
    assert M==sp.Matrix(n+1,n+1,lambda i,j:int(j==i+1))
    # matrix of D*: column j = coordinates of e_j o D, i.e. its values on the b_i
    N=sp.Matrix(n+1,n+1,lambda i,j:e(j,sp.diff(B[i],x)))
    assert N==sp.Matrix(n+1,n+1,lambda i,j:int(i==j+1)) and N==M.T
    # e_j o D = e_{j+1} on a generic polynomial
    c=sp.symbols('c0:%d'%(n+1)); p=sum(ci*x**i for i,ci in enumerate(c))
    assert all(sp.expand(e(j,sp.diff(p,x))-e(j+1,p))==0 for j in range(n+1))
print('duality, both matrices, D*e_j=e_{j+1} verified for n=0..7')
