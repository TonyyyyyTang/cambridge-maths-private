"""Blind audit check for IB/2003/P3/q13E (Claude Opus 5.5 fresh auditor).
Only part (d)/(e) has computable content: the example f(z) = sin(pi/z)."""
import sympy as sp
import mpmath as mp

z = sp.symbols('z')
f = sp.sin(sp.pi/z)
vals = [sp.simplify(f.subs(z, sp.Rational(1, n))) for n in range(1, 51)]
assert all(v == 0 for v in vals)
print("f(1/n) = 0 exactly for n = 1..50: OK")
print("f(2) =", f.subs(z, 2), "(so f is not identically 0)")
# Laurent expansion about 0: sin(pi/z) = sum_k (-1)^k pi^(2k+1) z^-(2k+1)/(2k+1)!; every odd negative power occurs
w = sp.symbols('w')
ser = sp.series(sp.sin(sp.pi*w), w, 0, 12).removeO()
coeffs = [ser.coeff(w, n) for n in range(12)]
print("coefficients of z^-n, n=0..11:", coeffs)
assert all(coeffs[n] != 0 for n in range(1, 12, 2))
# unbounded but not tending to infinity near 0: |f(i/n)| = sinh(n pi) -> infinity, f(1/n)=0
for n in [1, 2, 5, 10]:
    print(f"n={n}: |f(i/n)| = {mp.nstr(abs(mp.sin(mp.pi/(1j/n))), 8)}, f(1/n) = {mp.nstr(mp.sin(mp.pi*n), 3)}")
# A function with a pole cannot vanish on 1/n: e.g. check (b)-style argument numerically is not needed.
