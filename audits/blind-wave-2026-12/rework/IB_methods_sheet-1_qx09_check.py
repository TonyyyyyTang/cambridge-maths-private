import sympy as sp, numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh
x=sp.symbols('x')
p=[sp.Function(f'p{i}')(x) for i in range(5)]
u=sp.Function('u')(x)
D=lambda f,n: sp.diff(f,x,n) if n else f
adj=sp.expand(sum((-1)**r*D(p[r]*u,r) for r in range(5)).doit())
L=sum(p[r]*D(u,r) for r in range(5))
diff=sp.expand(adj-L)
c=[diff.coeff(D(u,r)) if r else None for r in range(5)]
c[0]=sp.expand(diff-sum(c[r]*D(u,r) for r in range(1,5))).coeff(u)
print('adjoint minus L coefficients r=4..0:',[sp.simplify(c[r]) for r in (4,3,2,1,0)])
cond={p[3]:2*D(p[4],1)}
p1=D(p[2],1)-D(p[4],3)
sub=[sp.simplify(e.subs(p[1],p1).subs(p[3],2*D(p[4],1)).doit()) for e in c]
assert sub==[0]*5
# inner-product test with concrete coefficients, good and bad
a=1+x+x**3; q=x**2+2; z=sp.exp(0)*x
def ip(P,f,g): return sp.integrate(sp.expand(f*sum(P[r]*D(g,r) for r in range(5))),(x,0,1))
f=x**2*(1-x)**2; g=f*(1+3*x+x**4)
good=[z,D(q,1)-D(a,3),q,2*D(a,1),a]
bad1=list(good);bad1[1]+=1
bad2=list(good);bad2[3]+=x
vals=[sp.simplify(ip(P,f,g)-ip(P,g,f)) for P in (good,bad1,bad2)]
print('<f,Lg>-<g,Lf> good,bad1,bad2:',vals); assert vals[0]==0 and vals[1]!=0 and vals[2]!=0
# eigenvalues: roots versus an independent Ritz computation (integer-Legendre-type basis)
F=lambda k:np.cos(k)-1/np.cosh(k)
ks=[]
for n in range(1,9):
    lo,hi=((n+.5)*np.pi,(n+1)*np.pi) if n%2 else (n*np.pi,(n+.5)*np.pi)
    ks.append(brentq(F,lo+1e-9*0+ (0 if n%2 else 1e-3),hi-(1e-3 if n%2 else 0),xtol=1e-14))
grid=np.linspace(1e-2,8.4*np.pi,400001); s=np.sign(F(grid)); print('sign changes below 8.4pi:',int((s[1:]!=s[:-1]).sum()))
assert (s[1:]!=s[:-1]).sum()==7
N=16; xs,w=np.polynomial.legendre.leggauss(60); t=(xs+1)/2; w=w/2
from numpy.polynomial import Polynomial as P, legendre as Lg
X=P([0,1]); base=[]
for j in range(N): base.append(X**2*(1-X)**2*Lg.Legendre.basis(j).convert(kind=P)(2*X-1))
A=np.array([[np.sum(w*b.deriv(2)(t)*d.deriv(2)(t)) for d in base] for b in base]); B=np.array([[np.sum(w*b(t)*d(t)) for d in base] for b in base])
ev=eigh(A,B,eigvals_only=True)
for n in range(1,7):
    print(n,ks[n-1],ks[n-1]**4,ev[n-1],ks[n-1]**4/((n+.5)*np.pi)**4, (ks[n-1]-(n+.5)*np.pi)/(-(-1)**n*2*np.exp(-(n+.5)*np.pi)))
    assert abs(ev[n-1]/ks[n-1]**4-1)<1e-4
print('PASS')
