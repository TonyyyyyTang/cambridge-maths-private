import sympy as sp
A=sp.Matrix([[10,6,-2,1],[10,10,-5,0],[-2,2,-2,1],[1,3,-2,3]]); b=sp.Matrix([-2,0,2,1])
l=sp.symbols('l21 l31 l41 l32 l42 l43'); 
u=sp.symbols('u11 u12 u13 u14 u22 u23 u24 u33 u34 u44')
L=sp.Matrix([[1,0,0,0],[l[0],1,0,0],[l[1],l[3],1,0],[l[2],l[4],l[5],1]])
U=sp.Matrix([[u[0],u[1],u[2],u[3]],[0,u[4],u[5],u[6]],[0,0,u[7],u[8]],[0,0,0,u[9]]])
sol=sp.solve(list(L*U-A),l+u,dict=True); print("all factorizations:",sol); assert len(sol)==1
s=sp.symbols('s'); R=sp.Rational
Ls=sp.Matrix([[1,0,0,0],[1,1,0,0],[-R(1,5),R(4,5),1,0],[R(1,10),R(3,5),s,1]])
Us=sp.Matrix([[10,6,-2,1],[0,4,-3,-1],[0,0,0,2],[0,0,0,R(7,2)-2*s]])
assert sp.simplify(Ls*Us-A)==sp.zeros(4); print("L(s)U(s)=A for all s")
print("leading minors",[A[:k,:k].det() for k in range(1,5)],"rank",A.rank())
print("y",(Ls.LUsolve(b)).applyfunc(sp.simplify).T)
x=sp.symbols('x1:5'); print("solutions",sp.linsolve((A,b),*x)); print("null",A.nullspace())
t=sp.symbols('t'); X=sp.Matrix([-R(1,2)-t/4,R(1,2)+3*t/4,t,0]); assert sp.simplify(A*X-b)==sp.zeros(4,1); print("family verified")
