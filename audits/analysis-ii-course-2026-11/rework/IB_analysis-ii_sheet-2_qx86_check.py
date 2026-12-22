import numpy as np
import sympy as sp

x, t = sp.symbols('x t', real=True)
# exact example g = x-t (M=1), f = 6t-2
Gf = sp.expand(sp.integrate((x-t)*(6*t-2), (t, 0, 1)))
assert Gf == x-1
L1 = lambda F, v, z: abs(sp.integrate(F, (v, 0, z))) + abs(sp.integrate(F, (v, z, 1)))   # z: only sign change
nf, nG = L1(6*t-2, t, sp.Rational(1, 3)), L1(Gf, x, 1)
assert nf == sp.Rational(5, 3) and nG == sp.Rational(1, 2) and nG <= nf   # L1 bound with M=1
assert 1 <= 1*nf                                                        # sup|Gf|=1 <= M|f|_1

# midpoint-rule versions of the inequalities
N = 800
s = (np.arange(N)+.5)/N
X, T = np.meshgrid(s, s, indexing='ij')
rng = np.random.default_rng(0)
for g in (np.cos(3*X+5*T), np.exp(X*T)-1.5, np.abs(X-T), X-2*T**2):
    M = np.abs(g).max()
    osc = np.abs(g[1:]-g[:-1]).max()
    fs = [np.polyval(rng.normal(size=6), s) for _ in range(10)]
    fs += [n*np.maximum(0, 1-n*np.abs(s-.4)) for n in (5, 20, 80)]   # spikes: L1 norm 1, sup norm n
    for f in fs:
        F = g@f/N
        n1, ninf = np.abs(f).mean(), np.abs(f).max()
        assert np.abs(F).max() <= M*n1*(1+1e-12) <= M*ninf*(1+1e-11)
        assert np.abs(F).mean() <= M*n1*(1+1e-12)
        assert np.abs(F[1:]-F[:-1]).max() <= osc*n1*(1+1e-9)
    a, b = fs[0], fs[1]
    assert np.allclose(g@(2*a-3*b), 2*(g@a)-3*(g@b))
print("PASS: |Gf|_inf <= M|f|_1 <= M|f|_inf, |Gf|_1 <= M|f|_1, linearity, exact example")
