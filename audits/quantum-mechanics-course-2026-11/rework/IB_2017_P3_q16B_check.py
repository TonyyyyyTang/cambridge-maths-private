"""Blind audit check, IB 2017 P3 q16B."""
import sympy as sp
x = sp.symbols('x1:4', real=True)
hb, al, K = sp.symbols('hbar alpha K', positive=True)
r = sp.sqrt(sum(t**2 for t in x))
p = lambda i, f: -sp.I*hb*sp.diff(f, x[i])
def L(i, f):
    j, k = (i+1) % 3, (i+2) % 3
    return x[j]*p(k, f) - x[k]*p(j, f)
f = sp.Function('f')(*x)
# commutator [L3,x1] = i hbar x2
assert sp.simplify(L(2, x[0]*f) - x[0]*L(2, f) - sp.I*hb*x[1]*f) == 0
psi = K*(x[0]+x[1]+2*x[2])*sp.exp(-al*r)
L2 = sum(L(i, L(i, psi)) for i in range(3))
assert sp.simplify(L2 - 2*hb**2*psi) == 0
assert sp.simplify(L(2, psi) + sp.I*hb*K*(x[0]-x[1])*sp.exp(-al*r)) == 0
# spherical integrals
R, th, ph = sp.symbols('R theta phi', positive=True)
sph = {x[0]: R*sp.sin(th)*sp.cos(ph), x[1]: R*sp.sin(th)*sp.sin(ph), x[2]: R*sp.cos(th)}
def integ(poly, a):  # integral of poly * exp(-2 a r)
    g = sp.expand(sp.expand(poly).subs(sph, simultaneous=True)*R**2*sp.sin(th))
    g = sp.integrate(g, (ph, 0, 2*sp.pi))
    g = sp.integrate(sp.expand(g), (th, 0, sp.pi))
    return sp.simplify(sp.integrate(sp.expand(g)*sp.exp(-2*a*R), (R, 0, sp.oo)))
u = x[0]+x[1]+2*x[2]
N = integ(u**2, al)
assert sp.simplify(N - 6*sp.pi/al**5) == 0
Lexp = integ(u*(-sp.I*hb)*(x[0]-x[1]), al)
assert Lexp == 0
L2exp = sp.simplify(integ(hb**2*(x[0]-x[1])**2, al)/N)
assert sp.simplify(L2exp - hb**2/3) == 0       # <L3^2>: P(+-1)=1/6 each
# m-decomposition: x1+x2 = c_+ (x1+i x2) + c_- (x1-i x2), |c_+|=|c_-|
cp, cm = (1-sp.I)/2, (1+sp.I)/2
assert sp.expand(cp*(x[0]+sp.I*x[1])+cm*(x[0]-sp.I*x[1])-x[0]-x[1]) == 0
assert sp.Abs(cp) == sp.Abs(cm)
# uncertainty relation on a state with <x2> != 0 and <L3> != 0:
# phi = (x2 + b + i c x1) exp(-r)
b, c = sp.Rational(3, 2), sp.Rational(1, 2)
q = x[1]+b+sp.I*c*x[0]; qb = x[1]+b-sp.I*c*x[0]
n0 = integ(q*qb, 1)
ex = lambda op: sp.simplify(integ(qb*op, 1)/n0)
Lq = sp.expand(L(2, q)); LLq = sp.expand(L(2, Lq))   # L3 kills exp(-r)
mL, vL = ex(Lq), ex(LLq); mx, vx = ex(x[0]*q), ex(x[0]**2*q); m2 = ex(x[1]*q)
assert mL != 0 and m2 != 0 and sp.im(mL) == 0
lhs = (vL-mL**2)*(vx-mx**2); rhs = m2**2/4*hb**2
assert float((lhs-rhs).subs(hb, 1)) > 0
print("uncertainty test: LHS^2 =", sp.N(lhs.subs(hb, 1), 6), " M^2 =", sp.N(rhs.subs(hb, 1), 6))
print("PASS: [L3,x1]=i hbar x2; L^2 psi=2 hbar^2 psi (l=1); <L3>=0; int|psi|^2=6 pi K^2/alpha^5")
