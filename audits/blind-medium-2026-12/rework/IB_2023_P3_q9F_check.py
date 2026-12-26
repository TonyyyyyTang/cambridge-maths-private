from sympy import *
x=symbols('x')
al=lambda f: expand(x*diff(f,x,2)+(1-x)*diff(f,x))
ip=lambda f,g: sum(c*factorial(m[0]) for m,c in Poly(expand(f*g),x).terms())
assert integrate(x**3*exp(-x),(x,0,oo))==6
for n in range(7):
    B=[x**k for k in range(n+1)]
    M=Matrix(n+1,n+1,lambda i,j: Poly(al(B[j]),x).coeff_monomial(x**i))
    G=Matrix(n+1,n+1,lambda i,j: ip(B[i],B[j]))
    assert (M.T*G-G*M).is_zero_matrix            # self-adjoint
    assert all(G[:k,:k].det()>0 for k in range(1,n+2))  # positive definite
    assert M.eigenvals()=={-k:1 for k in range(n+1)}
for f,l in [(Integer(1),0),(x-1,-1),(x**2-4*x+2,-2)]:
    assert expand(al(f)-l*f)==0
assert ip(1,x-1)==ip(1,x**2-4*x+2)==ip(x-1,x**2-4*x+2)==0
print("PASS: Gram positive definite, self-adjoint, spectrum 0..-n (n<=6), n=2 eigenvectors orthogonal")
