import cmath, random
import sympy as sp
a = sp.Symbol("a", real=True); z = sp.Symbol("z"); k1, k2, yn = sp.symbols("k1 k2 yn")
q = sp.Rational(1, 4)
# apply the scheme itself to y' = lam*y; K = h*k, z = h*lam
sol = sp.solve([k1 - z*(yn + q*k1 + (q-a)*k2), k2 - z*(yn + (q+a)*k1 + q*k2)], [k1, k2], dict=True)[0]
r = sp.cancel(sp.together((yn + (sol[k1]+sol[k2])/2)/yn))
N = 1 + z/2 + a**2*z**2; D = 1 - z/2 + a**2*z**2
assert sp.simplify(r - N/D) == 0
x, y = sp.symbols("x y", real=True)
m2 = lambda e: sp.expand(sp.expand(e.subs(z, x+sp.I*y)) * sp.expand(e.subs(z, x-sp.I*y)))
assert sp.expand(m2(N) - m2(D) - 2*x*(1 + a**2*(x**2+y**2))) == 0      # |N|^2-|D|^2
assert sp.expand(sp.det(sp.eye(2) - z*sp.Matrix([[q, q-a], [q+a, q]])) - D) == 0
random.seed(2)
def step(av, zv):  # solve stage equations numerically
    m11, m12, m21, m22 = 1-zv/4, -zv*(.25-av), -zv*(.25+av), 1-zv/4
    d = m11*m22 - m12*m21
    return 1 + .5*(zv*(m22-m12) + zv*(m11-m21))/d
for av in [0, .05, .25, -.25, 3**.5/6, .5, -1, 3, 50]:
    for _ in range(4000):
        zv = complex(-10**random.uniform(-3, 2), random.choice([-1, 1])*10**random.uniform(-3, 2))
        assert abs(step(av, zv)) < 1
        zr = complex(-zv.real, zv.imag)
        assert abs(1 + zr/2 + av**2*zr**2) > abs(1 - zr/2 + av**2*zr**2)   # right half-plane excluded
    for yy in (.1, 1, 7.3):
        assert abs(abs(step(av, 1j*yy)) - 1) < 1e-9
print("PASS r=(1+z/2+a^2z^2)/(1-z/2+a^2z^2); |N|^2-|D|^2=2Re z(1+a^2|z|^2); A-stable for every real a")
