import sympy as sp
from mpmath import mp, quad, exp, besselj, sqrt, inf, diff, mpf, quadosc
mp.dps = 20
R, z, l = sp.symbols('R z lambda', positive=True)
lap = lambda u: sp.diff(u,R,2)+sp.diff(u,R)/R+sp.diff(u,z,2)
assert sp.simplify(lap(1/sp.sqrt(R**2+z**2))) == 0
m = lap(sp.exp(-l*z)*sp.besselj(0,l*R))
for v in ({R:1.3,z:0.4,l:2.1},{R:0.2,z:1.7,l:5.0}):
    assert abs(sp.N(m.subs(v))) < 1e-12
def u2(Rv, zv, f=lambda s: 1):
    Rv, zv = mpf(Rv), mpf(zv); L = 50/zv; n = int(L*max(Rv,1)/3)+2
    return quad(lambda s: f(s)*exp(-s*zv)*besselj(0,s*Rv), [L*j/n for j in range(n+1)])
for Rv, zv in ((1,1),(2.5,0.7),(0.3,2),(0,1.5)):
    a, b = u2(Rv,zv), 1/sqrt(mpf(Rv)**2+mpf(zv)**2)
    print('R,z =',Rv,zv,' u2 =',mp.nstr(a,14),' 1/r =',mp.nstr(b,14)); assert abs(a-b) < 1e-12
# z=0 plane, conditionally convergent
z0 = quadosc(lambda s: besselj(0,2.5*s), [0,inf], omega=2.5)
print('z=0, R=2.5:', z0, ' 1/R =', 1/2.5); assert abs(z0-0.4) < 1e-6
# harmonicity for another f, by finite differences of the integral
g = lambda s: s/(1+s*s); h = mpf('1e-3'); Rv, zv = mpf(1.1), mpf(1.2)
U = lambda a,b: u2(a,b,g)
L = (U(Rv+h,zv)+U(Rv-h,zv)+U(Rv,zv+h)+U(Rv,zv-h)-4*U(Rv,zv))/h**2 + (U(Rv+h,zv)-U(Rv-h,zv))/(2*h*Rv)
print('Laplacian (finite diff) for f=s/(1+s^2):', mp.nstr(L,5)); assert abs(L) < 1e-5
print('PASS')
