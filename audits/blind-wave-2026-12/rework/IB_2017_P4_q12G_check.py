import sympy as sp
x,y,t=sp.symbols('x y t',real=True); th=sp.symbols('theta',real=True); r=sp.symbols('r',positive=True)
f=(x**3+2*y**4)/(x**2+y**2)
fx0=sp.limit(f.subs({x:t,y:0})/t,t,0); fy0=sp.limit(f.subs({x:0,y:t})/t,t,0)
assert (fx0,fy0)==(1,0)
q=sp.simplify(((f-fx0*x-fy0*y)/sp.sqrt(x**2+y**2)).subs({x:r*sp.cos(th),y:r*sp.sin(th)}))
lim=sp.limit(q,r,0,'+')
assert sp.simplify(lim+sp.cos(th)*sp.sin(th)**2)==0
assert sp.simplify(lim.subs(th,sp.pi/4)+1/(2*sp.sqrt(2)))==0
print("remainder/r at origin ->",sp.simplify(lim)," so not differentiable at 0")
# differentiability at sample non-zero points: remainder/|h| shrinks linearly
import mpmath as mp
F=lambda a,b:(a**3+2*b**4)/(a**2+b**2)
gx,gy=sp.lambdify((x,y),sp.diff(f,x)),sp.lambdify((x,y),sp.diff(f,y))
mp.mp.dps=40
for a,b in [(1,0),(0,1),(-2,3),(mp.mpf('.01'),mp.mpf('-.02'))]:
    a,b=mp.mpf(a),mp.mpf(b)
    for h in ['1e-6','1e-9']:
        h=mp.mpf(h); m=max(abs(F(a+h*mp.cos(s),b+h*mp.sin(s))-F(a,b)-h*(gx(a,b)*mp.cos(s)+gy(a,b)*mp.sin(s)))/h for s in [mp.mpf(k)/3 for k in range(20)])
        assert m<1000*h
print("remainder/|h| = O(|h|) at sample non-zero points: OK")
