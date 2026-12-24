import sympy as sp
from mpmath import quad,inf,mpf,exp,mpc,factorial,pi as PI
x,y=sp.symbols('x y',positive=True); k=sp.Symbol('k',real=True)
Fn=lambda n,v: v**(n-1)*sp.exp(-v)/sp.factorial(n-1)
cur=sp.exp(-x)
for n in range(2,8):
    cur=sp.simplify(sp.integrate(sp.expand(sp.exp(-(x-y))*cur.subs(x,y)),(y,0,x)))
    assert sp.simplify(cur-Fn(n,x))==0
print('F_n verified by direct convolution n<=7')
for n in range(1,6):
    for kk in [0,0.7,-2.3]:
        v=quad(lambda s: exp(-mpc(1,kk)*s)*s**(n-1)/factorial(n-1),[0,5,20,inf]); assert abs(v-1/mpc(1,kk)**n)<1e-10
print('transform (1+ik)^-n verified')
for n in range(0,7):
    I=quad(lambda q:1/(1+q*q)**(n+1),[-inf,-1,0,1,inf]); c=PI*factorial(2*n)/(4**n*factorial(n)**2)
    assert abs(I-c)<1e-10; print(n,I,c)
# non-trivial complex Parseval: f=exp(-x^2/2+i x)(1+i x)
import mpmath as mp
f=lambda s: mp.exp(-s*s/2+1j*s)*(1+1j*s)
fh=lambda q: mp.quad(lambda s: mp.exp(-1j*q*s)*f(s),mp.linspace(-9,9,7))
a=mp.quad(lambda s:abs(f(s))**2,[-9,0,9]); b=mp.quad(lambda q:abs(fh(q))**2,[-8,1,10])/(2*mp.pi)
print('Parseval',a,b); assert abs(a-b)<1e-8; print('OK')
