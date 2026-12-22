"""Blind audit check for IB/2007/P3/q2A: exact symbolic matrices, l at general angle phi, P general."""
import sympy as sp
al, ph, p1, p2, x, y, s = sp.symbols('alpha phi p1 p2 x y s', real=True)
Rot = lambda t: sp.Matrix([[sp.cos(t), -sp.sin(t)], [sp.sin(t), sp.cos(t)]])
Ref = lambda t: sp.Matrix([[sp.cos(2*t), sp.sin(2*t)], [sp.sin(2*t), -sp.cos(2*t)]])
P, v = sp.Matrix([p1, p2]), sp.Matrix([x, y])
rho = lambda w: P + Ref(ph)*(w - P)
tau = lambda w: P + Rot(al)*(w - P)
refl_m = lambda w: P + Ref(ph + al/2)*(w - P)
Z = sp.zeros(2, 1)
simp = lambda M: M.applyfunc(lambda e: sp.simplify(sp.expand(e.rewrite(sp.exp))))
assert simp(tau(rho(v)) - refl_m(v)) == Z
m_pt = P + s*sp.Matrix([sp.cos(ph + al/2), sp.sin(ph + al/2)])
assert simp(tau(rho(m_pt)) - m_pt) == Z
print('tau rho = reflection in line through P at angle +alpha/2 from l: ok')
# order matters: rho tau is reflection at -alpha/2
assert simp(rho(tau(v)) - (P + Ref(ph - al/2)*(v - P))) == Z
# concrete: l = x-axis, alpha = pi/2, (1,0)->(0,1), fixed line y=x
w = (Rot(sp.pi/2)*Ref(0)*sp.Matrix([1, 0]))
assert w == sp.Matrix([0, 1]) and Rot(sp.pi/2)*Ref(0) == sp.Matrix([[0,1],[1,0]])
print('order check and alpha=pi/2 example: ok')
print('ALL CHECKS PASSED')
