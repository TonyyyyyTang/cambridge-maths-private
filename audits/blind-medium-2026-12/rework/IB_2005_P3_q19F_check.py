from sympy import *
import numpy as np
m=symbols('mu',nonzero=True); z=symbols('z')
A=Matrix(4,4,lambda i,j: 1/m if i==j else (1 if j==i+1 else (-1 if i==j+1 else 0)))
Dg=diag(*[1/m]*4); Lo=A.lower_triangular(-1); U=A.upper_triangular(1)
J=simplify(-Dg.inv()*(Lo+U)); G=simplify(-(Dg+Lo).inv()*U)
assert J==Matrix([[0,-m,0,0],[m,0,-m,0],[0,m,0,-m],[0,0,m,0]])
assert simplify(G+Matrix([[0,m,0,0],[0,m**2,m,0],[0,m**3,m**2,m],[0,m**4,m**3,m**2]]))==zeros(4)
assert expand(J.charpoly(z).as_expr()-(z**4+3*m**2*z**2+m**4))==0
assert expand(G.charpoly(z).as_expr()-z**2*(z**2+3*m**2*z+m**4))==0
c=(5**.5-1)/2; rng=np.random.default_rng(1)
for mu in (.1,.5,.99*c,1.01*c,.8,2,-.3,-.99*c,-1.01*c,-1):
    a=np.array(A.subs(m,Float(mu)).tolist(),float); b=rng.normal(size=4); s=np.linalg.solve(a,b)
    D=np.diag(np.diag(a)); l=np.tril(a,-1); u=np.triu(a,1)
    for name,P,N in (("J",D,l+u),("GS",D+l,u)):
        rho=max(abs(np.linalg.eigvals(-np.linalg.solve(P,N))))
        x=s+rng.normal(size=4); e0=np.linalg.norm(x-s)
        for _ in range(2000):
            x=np.linalg.solve(P,b-N@x)
            if np.linalg.norm(x-s)>1e8: break
        conv=np.linalg.norm(x-s)<1e-6*e0
        assert conv==(abs(mu)<c),(mu,name)
        assert abs(rho-(abs(mu)/c)**(1 if name=="J" else 2))<1e-6
print("PASS: matrices, characteristic polynomials, radii; actual iterations converge iff |mu|<(sqrt5-1)/2")
