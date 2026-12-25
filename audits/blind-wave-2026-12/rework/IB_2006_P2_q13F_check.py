import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y,s=sp.symbols('x y s')
def J(f,g): return sp.simplify(f.diff(x)*g.diff(y)-f.diff(y)*g.diff(x))
# Part 1: composition through R, generic functions
p=sp.Function('p')(x,y); a=sp.Function('a'); b=sp.Function('b')
assert J(a(p),b(p))==0; print('J of a map through R vanishes (generic functions)')
# Converse on an example whose level sets are not explicit: g=G(f)
f=y+sp.sin(x*y)/2+x**2+sp.exp(x)*y**2/3; g=sp.sin(3*f)+f**2
assert J(f,g)==0
e=g.diff(y)/f.diff(y)
assert sp.simplify(e*f.diff(x)-g.diff(x))==0; print('g_x = e f_x with e = g_y/f_y')
h=sp.lambdify((x,y),-f.diff(x)/f.diff(y)); F=sp.lambdify((x,y),[f,g]); fy=sp.lambdify((x,y),f.diff(y))
A=B=0.3; X,Y=np.meshgrid(np.linspace(-A,A,301),np.linspace(-B,B,301))
assert fy(X,Y).min()>0
M=abs(h(X,Y)).max(); d=min(A/3,B/(4*(M+1)))
rng=np.random.default_rng(1); worst=0; far=0
for _ in range(40):
    x0=rng.uniform(-d,d); y0=rng.uniform(-B/2,B/2)
    for end in (x0-2*d,x0+2*d):
        S=solve_ivp(lambda t,u:[h(t,u[0])],(x0,end),[y0],rtol=1e-11,atol=1e-13)
        assert S.success
        far=max(far,abs(S.y[0]).max())
        v=np.array(F(S.t,S.y[0])); worst=max(worst,abs(v-v[:,:1]).max())
print('delta=%.4f, max |alpha|=%.4f <= b=%.1f, max variation of F along curves=%.1e'%(d,far,B,worst))
assert worst<1e-9 and far<=B
# Counterexample to global curves: f=y+x^2+y^2, g=0: level sets are circles
c=sp.symbols('c'); assert sp.expand((y+x**2+y**2-c)-(x**2+(y+sp.Rational(1,2))**2-(c+sp.Rational(1,4))))==0
print('level sets of y+x^2+y^2 are circles, so curves are only local; ALL OK')
