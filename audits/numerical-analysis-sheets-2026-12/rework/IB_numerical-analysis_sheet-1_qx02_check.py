"""Blind audit check, sheet-1 qx02: cubic Hermite error formula on [0,1]."""
import sympy as sp
x, t, L = sp.symbols('x t lambda')
w = t**2*(t-1)**2
assert sp.diff(w, t, 4) == 24
assert [w.subs(t, 0), w.subs(t, 1), sp.diff(w, t).subs(t, 0), sp.diff(w, t).subs(t, 1)] == [0]*4
print("w'''' = 24, w and w' vanish at 0 and 1: ok")

def hermite(f):
    c = sp.symbols('c0:4')
    p = sum(ci*t**i for i, ci in enumerate(c))
    d = f - p
    s = sp.solve([d.subs(t, 0), d.subs(t, 1), sp.diff(d, t).subs(t, 0), sp.diff(d, t).subs(t, 1)], c, dict=True)
    assert len(s) == 1 and len(s[0]) == 4
    return p.subs(s[0])

# exact case: f = t^4 has constant f''''=24, so the error must be exactly w
assert sp.expand(t**4 - hermite(t**4) - w) == 0
print("f=t^4: error equals t^2(t-1)^2 exactly: ok")

# 24*(f-p)/w must lie in the range of f'''' on [0,1] (then the IVT gives a xi)
N = 400
for f in (sp.exp(3*t), sp.sin(7*t), 1/(1+t), t**7 - 3*t**5, sp.cos(20*t)):
    p = hermite(f)
    F = sp.lambdify(t, 24*(f-p)/w, 'mpmath'); D = sp.lambdify(t, sp.diff(f, t, 4), 'mpmath')
    q = [F(sp.Rational(k, N).evalf(40)) for k in range(1, N)]
    d = [D(sp.Rational(k, N).evalf(40)) for k in range(N+1)]
    assert min(d) <= min(q) and max(q) <= max(d), f
    print(f"f={f}: 24(f-p)/w in [{float(min(q)):.5g},{float(max(q)):.5g}] within f'''' range [{float(min(d)):.5g},{float(max(d)):.5g}]: ok")
