"""Blind audit check, sheet 3 qx10 (metric diag(-1,1,1,1), F^{0i}=E_i/c, F^{ij}=eps_ijk B_k)."""
import random
import sympy as sp
from sympy import Rational as Q

c, g, s, rho = sp.symbols('c gamma sigma rho', positive=True)
E = sp.Matrix(sp.symbols('E1:4', real=True))
B = sp.Matrix(sp.symbols('B1:4', real=True))
v = sp.Matrix(sp.symbols('v1:4', real=True))
eta = sp.diag(-1, 1, 1, 1)

def Fup(E, B, c):
    F = sp.zeros(4, 4)
    for i in range(3):
        F[0, i+1] = E[i]/c
        F[i+1, 0] = -E[i]/c
        for j in range(3):
            F[i+1, j+1] = sum(sp.LeviCivita(i, j, k)*B[k] for k in range(3))
    return F

# F from the potentials: F_{mu nu} = d_mu A_nu - d_nu A_mu, A_mu = (-phi/c, A)
t, x, y, z = sp.symbols('t x y z')
X = (x, y, z)
phi = sp.Function('phi')(t, *X)
A = [sp.Function('A%d' % i)(t, *X) for i in range(3)]
Al = [-phi/c] + A
d = lambda f, m: sp.diff(f, t)/c if m == 0 else sp.diff(f, X[m-1])
Fl = sp.Matrix(4, 4, lambda m, n: d(Al[n], m) - d(Al[m], n))
Ef = [-sp.diff(phi, X[i]) - sp.diff(A[i], t) for i in range(3)]
Bf = [sp.diff(A[2], y)-sp.diff(A[1], z), sp.diff(A[0], z)-sp.diff(A[2], x), sp.diff(A[1], x)-sp.diff(A[0], y)]
assert (eta*Fl*eta - Fup(Ef, Bf, c)).applyfunc(sp.simplify) == sp.zeros(4, 4)
print('F^{mu nu} from potentials: ok')

F = Fup(E, B, c)
U = g*sp.Matrix([c, *v])
Ul = eta*U
target = g*sp.Matrix([E.dot(v)/c, *(E + v.cross(B))])
assert (F*Ul - target).applyfunc(sp.expand) == sp.zeros(4, 1)
print('F^{mu nu}U_nu: ok')

# current formula solves all four components of the covariant law, given gamma^2(1-v^2/c^2)=1
J = rho*v + s*g*(E + v.cross(B) - v.dot(E)*v/c**2)
j = sp.Matrix([rho*c, *J])
res = j + (j.T*Ul)[0]*U/c**2 - s*F*Ul
res = res.subs(g, 1/sp.sqrt(1 - v.dot(v)/c**2)).applyfunc(sp.simplify)
assert res == sp.zeros(4, 1)
print('general current formula satisfies the covariant law: ok')

# independent: exact rational boosts of rest-frame Ohm's law
random.seed(5)
speeds = [(Q(2, 7), Q(3, 7), Q(6, 7), Q(3, 5)), (Q(1, 3), Q(2, 3), Q(-2, 3), Q(5, 13)), (Q(4, 9), Q(-4, 9), Q(7, 9), Q(12, 13))]
for n1, n2, n3, b in speeds:
    n = sp.Matrix([n1, n2, n3]); assert n.dot(n) == 1
    cc = Q(3, 2); G = 1/sp.sqrt(1 - b**2); vv = b*cc*n
    r = lambda: Q(random.randint(-9, 9), random.randint(1, 7))
    E0 = sp.Matrix([r(), r(), r()]); B0 = sp.Matrix([r(), r(), r()]); sg = Q(5, 3)
    L = sp.zeros(4, 4); L[0, 0] = G
    for i in range(3):
        L[0, i+1] = L[i+1, 0] = G*b*n[i]
        for k in range(3):
            L[i+1, k+1] = (1 if i == k else 0) + (G-1)*n[i]*n[k]
    F1 = L*Fup(E0, B0, cc)*L.T
    E1 = sp.Matrix([cc*F1[0, i+1] for i in range(3)])
    B1 = sp.Matrix([F1[2, 3], F1[3, 1], F1[1, 2]])
    for r0 in (r() + 11, 0):
        jl = L*sp.Matrix([cc*r0, *(sg*E0)])
        rh, Jl = jl[0]/cc, jl[1:, 0]
        f = E1 + vv.cross(B1)
        assert Jl == rh*vv + sg*G*(f - vv.dot(E1)*vv/cc**2)
        if r0 == 0:
            assert Jl == sg*G*f and rh == sg*G*vv.dot(E1)/cc**2
print('boosted rest-frame Ohm law, 3 velocities, neutral and charged: ok')
