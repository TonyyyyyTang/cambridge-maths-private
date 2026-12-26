import sympy as sp
A=sp.Matrix([[2,4],[1,-1],[2,1]]); b=sp.Matrix([1,5,1])
def H(u): return sp.eye(3)-2*u*u.T/(u.T*u)[0]
H1=H(sp.Matrix([-1,1,2])); H2=H(sp.Matrix([0,-1,1]))
Q=H1*H2; R=Q.T*A
assert Q.T*Q==sp.eye(3) and R==sp.Matrix([[3,3],[0,3],[0,0]]) and Q.T*b==sp.Matrix([3,-3,3])
xs=(A.T*A).LUsolve(A.T*b); r=A*xs-b     # independent route: normal equations
print("Q =",Q.tolist()); print("x* =",list(xs)," residual =",list(r)," norm =",r.norm())
assert xs==sp.Matrix([2,-1]) and r.norm()==3 and A.T*r==sp.zeros(2,1)
p,q=sp.symbols('p q',real=True); d=sp.Matrix([p,q])
F=sp.expand(((A*(xs+d)-b).T*(A*(xs+d)-b))[0]); print("|A(x*+d)-b|^2 =",F)
assert sp.expand(F-9-((A*d).T*(A*d))[0])==0
print("all OK")
