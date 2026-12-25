import sympy as sp
from sympy.calculus.euler import euler_equations
t,*X=sp.symbols('t x1 x2 x3')
F,A,B=[sp.Function(n)(t,*X) for n in('phi','alpha','beta')]
u=[F.diff(q)+B*A.diff(q) for q in X]
dot=lambda a,g:sum(a[i]*g.diff(X[i]) for i in range(3))
Lag=-B*A.diff(t)-sum(c**2 for c in u)/2
E=[q.lhs for q in euler_equations(Lag,[F,A,B],[t,*X])]
div=sum(u[i].diff(X[i]) for i in range(3))
z=lambda q:sp.simplify(sp.expand(q.doit()))
print('phi:',z(E[0]-div),' alpha:',z(E[1]-(B.diff(t)+dot(u,B)+B*div)),' beta:',z(E[2]+A.diff(t)+dot(u,A)))
p=-sum(c**2 for c in u)/2-F.diff(t)-B*A.diff(t)
Da=A.diff(t)+dot(u,A); Db=B.diff(t)+dot(u,B)
print('momentum identity:',[z(u[i].diff(t)+dot(u,u[i])+p.diff(X[i])-(Db*A.diff(X[i])-Da*B.diff(X[i]))) for i in range(3)])
