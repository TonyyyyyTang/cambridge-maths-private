"""Blind audit checks, IB/2025/P1/q2F: energy, geodesic equations, normal plane sections."""
import sympy as sp
t, u, v = sp.symbols('t u v')
U, V = sp.Function('U')(t), sp.Function('V')(t)
p, q = sp.symbols('p q')
on = lambda e: e.subs({p: U.diff(t), q: V.diff(t)}).subs({u: U, v: V}).doit()
# half of the E-L expression equals gamma''.sigma_u (resp. sigma_v), on explicit surfaces with arbitrary u(t), v(t)
for w, dw in ((u, p), (v, q)):
    for X in ([u, v, u**2-3*u*v+v**3], [sp.cos(u)*(2+sp.cos(v)), sp.sin(u)*(2+sp.cos(v)), sp.sin(v)], [u+v**2, u*v, sp.exp(u)-v]):
        X = [sp.sympify(a) for a in X]; sx = sp.Matrix(X)
        a, b = sx.diff(u), sx.diff(v); e, f, g = a.dot(a), a.dot(b), b.dot(b)
        l = e*p**2+2*f*p*q+g*q**2
        el = on(l.diff(dw)).diff(t)/2-on(l.diff(w))/2
        rhs = on(sx).diff(t, 2).dot(on(a if w == u else b))
        assert sp.simplify(el-rhs) == 0
print("(1/2)(d/dt L_{u'} - L_u) = gamma''.sigma_u and the v analogue: verified on 3 surfaces, arbitrary u(t), v(t)")
# normal plane section: ellipsoid x^2+4y^2+9z^2=1 cut by y=0 contains the normal (x,4y,9z) there
th = sp.Function('th')(t)
c = sp.Matrix([sp.cos(th), 0, sp.sin(th)/3]); N = sp.Matrix([c[0], 0, 9*c[2]])
sp2 = sp.sin(th)**2+sp.cos(th)**2/9          # |c'|^2 = th'^2 * sp2
acc = c.diff(t, 2); cr = acc.cross(N)
k = sp.symbols('k', positive=True)
thd = k/sp.sqrt(sp2); thdd = sp.diff(thd.subs(th, u), u).subs(u, th)*thd
cr = cr.subs(th.diff(t, 2), thdd).subs(th.diff(t), thd)
assert all(sp.simplify(z) == 0 for z in cr)
print("ellipsoid section y=0 at constant speed: eta'' x N = 0")
# control: section not containing the normal is not geodesic: unit sphere, z=1/2
c = sp.Matrix([sp.cos(t), sp.sin(t), 1/sp.sqrt(3)]); assert c.diff(t, 2).cross(c) != sp.zeros(3, 1)
print("control (small circle, plane does not contain N): eta'' x N != 0")
print("PASS")
