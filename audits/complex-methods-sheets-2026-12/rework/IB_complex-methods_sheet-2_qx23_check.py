"""Auditor's checks for IB/complex-methods/sheet-2/qx23."""
import sympy as sp, mpmath as mp
mp.mp.dps = 30
z, a = sp.symbols('z a')
# residues of f and g at z = n pi (local variable w), and at the other poles
w, n = sp.symbols('w n'); n_i = sp.symbols('n', integer=True)
cotres = sp.residue(sp.cot(w), w, 0); assert cotres == 1
ra = [sp.Rational(1, 3), 2 + sp.I/5]
for a0 in ra:
    f = lambda s: mp.cot(s)/(s**2 + mp.pi**2*mp.mpmathify(sp.N(a0, 30))**2)
    g = lambda s: mp.cot(s)/(s + mp.pi*mp.mpmathify(sp.N(a0, 30)))**2
    A = mp.mpmathify(sp.N(a0, 30))
    def res(h, c, r=mp.mpf(1)/20):   # residue by the trapezoidal rule on a small circle
        M = 64
        return sum(h(c + r*mp.expjpi(2*mp.mpf(k)/M))*r*mp.expjpi(2*mp.mpf(k)/M) for k in range(M))/M
    for s in (1, -1):
        assert abs(res(f, s*1j*mp.pi*A) + mp.coth(mp.pi*A)/(2*mp.pi*A)) < 1e-20
    assert abs(res(g, -mp.pi*A) + mp.csc(mp.pi*A)**2) < 1e-20
    for k in (-3, 0, 2):
        assert abs(res(f, k*mp.pi) - 1/(mp.pi**2*(k**2 + A**2))) < 1e-20
        assert abs(res(g, k*mp.pi) - 1/(mp.pi**2*(k + A)**2)) < 1e-20
print("residues ok")
# bound for cot on the squares
mx = 0
for N in range(0, 6):
    R = (N + mp.mpf(1)/2)*mp.pi
    for j in range(401):
        t = -R + 2*R*mp.mpf(j)/400
        mx = max(mx, abs(mp.cot(R + 1j*t)), abs(mp.cot(t + 1j*R)))
assert mx <= mp.coth(mp.pi/2) + mp.mpf(10)**-25
print("max |cot| on squares", mp.nstr(mx, 10), "<= coth(pi/2) =", mp.nstr(mp.coth(mp.pi/2), 10))
# the two sums, real and complex a
for A in (mp.mpf('0.3'), mp.mpf('2.7'), mp.mpc('0.4', '1.3'), mp.mpc('-1.2', '0.5')):
    # direct (extrapolated) summation, independent of the formulae being checked
    s1 = 1/A**2 + 2*mp.nsum(lambda k: 1/(k**2 + A**2), [1, mp.inf])
    s2 = 1/A**2 + mp.nsum(lambda k: 1/(k + A)**2 + 1/(k - A)**2, [1, mp.inf])
    assert abs(s1 - mp.pi/A*mp.coth(mp.pi*A)) < 1e-15
    assert abs(s2 - mp.pi**2/mp.sin(mp.pi*A)**2) < 1e-15
print("both sums ok for real and complex a")
L1 = sp.series(sp.pi*sp.coth(sp.pi*a)/a - 1/a**2, a, 0, 3)
L2 = sp.series(sp.pi**2/sp.sin(sp.pi*a)**2 - 1/a**2, a, 0, 3)
print("expansions:", L1, "|", L2)
assert sp.simplify(L1.removeO().subs(a, 0) - sp.pi**2/3) == 0
assert sp.simplify(L2.removeO().subs(a, 0) - sp.pi**2/3) == 0
print("sum 1/n^2 = pi^2/6 from each")
