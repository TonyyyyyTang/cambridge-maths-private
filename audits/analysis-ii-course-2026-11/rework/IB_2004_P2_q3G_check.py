import sympy as sp
import numpy as np
x = sp.symbols('x', real=True); n = sp.symbols('n', positive=True)
F = x/(1+n**2*x**2)
dF = sp.simplify(sp.diff(F, x))
assert dF.subs(x, 0) == 1
assert set(sp.solve(sp.numer(sp.together(dF)), x)) == {1/n, -1/n}
assert sp.simplify(F.subs(x, 1/n) - 1/(2*n)) == 0
# 1/(2n) - F = (n x - 1)^2 / (2n(1+n^2x^2)) >= 0
assert sp.simplify(1/(2*n) - F - (n*x-1)**2/(2*n*(1+n**2*x**2))) == 0
# integral bound on a non-symmetric uniformly convergent example G_n = |x| + F_n + 1/n
t = np.linspace(-1, 1, 200001); h = t[1]-t[0]
trap = lambda v: h*(v.sum()-0.5*(v[0]+v[-1]))
for N in (1, 3, 10, 100, 1000):
    f = t/(1+N**2*t**2)
    assert abs(np.abs(f).max()) <= 1/(2*N)+1e-12
    G = np.abs(t)+f+1/N
    assert abs(trap(G)-1) <= 2*np.abs(G-np.abs(t)).max()+1e-9
print("PASS: F_n = x/(1+n^2x^2) has sup norm 1/(2n), F_n'(0)=1, limit derivative 0; integral bound holds")
