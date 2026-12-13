"""Blind audit check for IB/2009/P1/q3D (Claude Opus 5.5 fresh auditor)."""
import sympy as sp

x, y, C = sp.symbols('x y C', real=True)
u = sp.exp(-x) * sp.cos(y)
# harmonic?
lap = sp.simplify(sp.diff(u, x, 2) + sp.diff(u, y, 2))
print("Laplacian of u:", lap)
# integrate v_y = u_x
phi = sp.Function('phi')
v_partial = sp.integrate(sp.diff(u, x), y)
print("integral of u_x dy:", v_partial)
# v_x must equal -u_y; find phi'(x)
phiprime = sp.simplify(-sp.diff(u, y) - sp.diff(v_partial, x))
print("phi'(x) =", phiprime)
v = v_partial + C
print("v =", v)
print("CR1 u_x - v_y:", sp.simplify(sp.diff(u, x) - sp.diff(v, y)))
print("CR2 u_y + v_x:", sp.simplify(sp.diff(u, y) + sp.diff(v, x)))
z = x + sp.I * y
f = sp.exp(-z) + sp.I * C
diff = sp.simplify(sp.expand_complex(f) - (u + sp.I * v))
print("f(z) = exp(-z) + iC matches u + iv:", diff == 0)
