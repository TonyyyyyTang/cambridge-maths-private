# Blind audit check for IB/2007/P1/q3F (Claude Opus 5.5 fresh auditor)
import sympy as sp
z, w = sp.symbols('z w')
n = sp.symbols('n', integer=True, nonnegative=True)
f = 2*z/(z**2+1)
N = 40
ser = sp.series(f.subs(z, 1+w), w, 0, N).removeO()
def a(k):
    return sp.nsimplify((-1)**k * sp.sqrt(2)**(1-k) * sp.cos((k+1)*sp.pi/4))
ok = all(sp.simplify(ser.coeff(w, k) - a(k)) == 0 for k in range(N))
print("closed form a_n = (-1)^n 2^{(1-n)/2} cos((n+1)pi/4) matches sympy series for n<%d:" % N, ok)
# alternative form from partial fractions
alt = lambda k: sp.simplify((-1)**k*((1-sp.I)**(-(k+1)) + (1+sp.I)**(-(k+1))))
print("partial-fraction form matches:", all(sp.simplify(sp.expand_complex(alt(k)) - a(k)) == 0 for k in range(N)))
print("first coefficients a_0..a_8:", [a(k) for k in range(9)])
# radius: limsup |a_n|^{1/n}; along n = 3 mod 4, |a_n| = 2^{(1-n)/2}
vals = [abs(float(a(k)))**(1.0/k) for k in range(200, 240) if a(k) != 0]
print("max |a_n|^(1/n), n in [200,240):", max(vals), " 1/sqrt2 =", 2**-0.5)
print("distance from 1 to poles +-i:", [sp.Abs(1 - p) for p in (sp.I, -sp.I)])
# numerical sum check inside the disc
zz = 1 + 1.2*sp.exp(sp.I*0.7)
s = sum(complex(a(k))*complex(zz-1)**k for k in range(400))
print("partial sum vs f at |z-1|=1.2:", s, complex(f.subs(z, zz)))
