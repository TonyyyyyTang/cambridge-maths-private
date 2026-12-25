"""curl(Du/Dt) = Dw/Dt - w.grad u for a general solenoidal field, and explicit Euler flows."""
import sympy as sp
x, y, z, t = c = sp.symbols('x y z t'); X = (x, y, z)
def curl(a): return sp.Matrix([a[2].diff(y)-a[1].diff(z), a[0].diff(z)-a[2].diff(x), a[1].diff(x)-a[0].diff(y)])
def adv(a, b): return sp.Matrix([sum(a[j]*b[i].diff(X[j]) for j in range(3)) for i in range(3)])
A = sp.Matrix([sp.Function(n)(x, y, z, t) for n in 'PQS'])
u = curl(A); w = curl(u)
res = curl(u.diff(t)+adv(u, u))-(w.diff(t)+adv(u, w)-adv(w, u))
assert all(sp.expand(r) == 0 for r in res); print("vorticity identity for general u = curl A: ok")
# plane flow: w.grad u = 0 and curl(acceleration) = Dw/Dt
psi = sp.Function('psi')(x, y, t); u = sp.Matrix([psi.diff(y), -psi.diff(x), 0]); w = curl(u)
assert adv(w, u) == sp.zeros(3, 1)
print("plane flow: w.grad u = 0")
# unsteady plane strain with spatially uniform vorticity W(t): Euler (curl acc = 0) forces W'=0
a, W = sp.Function('a')(t), sp.Function('W')(t)
u = sp.Matrix([a*x-W*y/2, W*x/2-a*y, 0])
print("curl of acceleration, plane strain + W(t):", list(sp.simplify(curl(u.diff(t)+adv(u, u)))))
# contrast in 3D: axial stretching amplifies vorticity
al, W0 = sp.symbols('alpha W0', positive=True); W = W0*sp.exp(al*t)
u = sp.Matrix([-al*x/2-W*y/2, -al*y/2+W*x/2, al*z])
assert sp.simplify(curl(u.diff(t)+adv(u, u))) == sp.zeros(3, 1) and sp.simplify(sum(u[i].diff(X[i]) for i in range(3))) == 0
print("3D stretching flow with W0 exp(alpha t) satisfies Euler: ok")
