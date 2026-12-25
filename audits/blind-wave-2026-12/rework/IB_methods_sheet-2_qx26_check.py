import sympy as sp, numpy as np
from scipy.optimize import brentq
from scipy.linalg import eig
x=sp.symbols('x'); p=[sp.Function(f'p{i}')(x) for i in range(5)]
u=sp.Function('u')(x); v=sp.Function('v')(x)
adj=sp.expand(sum((-1)**r*sp.diff(p[r]*v,x,r) for r in range(5)))
L=sum(p[r]*sp.diff(v,x,r) for r in range(5))
d=sp.expand(adj-L)
c=[sp.expand(d).coeff(sp.diff(v,x,r)) if r else sp.expand(d.subs(v,1).doit()) for r in range(5)]
print('coefficients of v^(r) in L*v-Lv:',c)
s={p[3]:2*p[4].diff(x)}; p1=p[2].diff(x)-p[4].diff(x,3)
print('vanish under conditions:',[sp.simplify(e.subs(p[1],p1).subs(p[3],2*p[4].diff(x)).doit()) for e in c])
Lu=lambda w:sum(q*sp.diff(w,x,r) for r,q in enumerate([p[0],p1,p[2],2*p[4].diff(x),p[4]]))
q=p[2]-p[4].diff(x,2)
form=lambda w:sp.diff(p[4]*w.diff(x,2),x,2)+sp.diff(q*w.diff(x),x)+p[0]*w
print("L=(p4 y'')''+(q y')'+p0 y:",sp.simplify((Lu(u)-form(u)).doit())==0)
B=v*sp.diff(p[4]*u.diff(x,2),x)-v.diff(x)*p[4]*u.diff(x,2)-u*sp.diff(p[4]*v.diff(x,2),x)+u.diff(x)*p[4]*v.diff(x,2)+q*(v*u.diff(x)-u*v.diff(x))
print('Lagrange identity:',sp.simplify(sp.expand((v*Lu(u)-u*Lu(v)-B.diff(x)).doit()))==0)
# eigenvalues: roots of cosh k cos k=1 against an independent Chebyshev discretisation of y''''=lam y
k=[brentq(lambda k:np.cos(k)-1/np.cosh(k),(n+.5)*np.pi-.3,(n+.5)*np.pi+.3,xtol=1e-14) for n in range(1,7)]
N=40; X=np.cos(np.pi*np.arange(N+1)/N); C=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
D=np.outer(C,1/C)/(X[:,None]-X[None,:]+np.eye(N+1)); D-=np.diag(D.sum(1)); D*=2
A=np.linalg.matrix_power(D,4); M=np.eye(N+1); I=np.eye(N+1)
for row,b in ((0,I[0]),(N,I[N]),(1,D[0]),(N-1,D[N])): A[row]=b; M[row]=0
w=eig(A,M,right=False); w=w[np.isfinite(w)&(abs(w)<1e6)]; print('max imag/real',max(abs(w.imag)/abs(w)))
w=np.sort(w.real)
for n in range(1,7): print(n,'k',round(k[n-1],8),'k^4',round(k[n-1]**4,5),'Chebyshev',round(w[n-1],5),'((n+1/2)pi)^4',round(((n+.5)*np.pi)**4,5),'delta/pred',(k[n-1]-(n+.5)*np.pi)/((-1)**(n+1)*2*np.exp(-(n+.5)*np.pi)))
z=np.linspace(1e-3,4.7,20000); print('no root in (0,3pi/2):',bool(np.all(np.cosh(z)*np.cos(z)<1)))
print('smallest eigenvalue positive, none missed:',w[0]>0,len(w[w<k[5]**4+1])==6)
