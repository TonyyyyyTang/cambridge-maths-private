# Blind audit check for IB/2010/P1/q13A (Claude Opus 5.5 fresh auditor)
import sympy as sp, mpmath as mp
from scipy.integrate import quad
import numpy as np
z = sp.symbols('z'); a = sp.symbols('a', positive=True)
# (a) residue of z e^{iz}/(z^2+a^2) at ia
res_a = sp.simplify(sp.residue(z*sp.exp(sp.I*z)/(z**2+a**2), z, sp.I*a))
print("(a) Res at ia:", res_a, "; pi*Im(2 pi i Res)/2... I1 =", sp.simplify(sp.im(2*sp.pi*sp.I*res_a)/2))
for av in (0.3, 1.0, 2.5):
    val, err = quad(lambda x: x/(x**2+av**2), 0, np.inf, weight='sin', wvar=1.0)
    print("   a=%.1f quad=%.12f  (pi/2)e^-a=%.12f" % (av, val, np.pi/2*np.exp(-av)))
# (b) residue at i with branch arg in (-pi/2, 3pi/2): z^{1/2}=e^{i pi/4}, log i = i pi/2
res_b = sp.exp(sp.I*sp.pi/4)*(sp.I*sp.pi/2)/(2*sp.I)
lhs = sp.expand_complex(2*sp.pi*sp.I*res_b)
print("(b) 2 pi i Res =", sp.simplify(lhs))
I2s, Js = sp.symbols('I2 J', real=True)
sol = sp.solve([sp.Eq(I2s, sp.im(lhs)), sp.Eq(I2s - sp.pi*Js, sp.re(lhs))], [I2s, Js])
print("   solved: I2 =", sp.nsimplify(sol[I2s]), " J =", sp.nsimplify(sol[Js]))
mp.mp.dps = 30
I2n = mp.quad(lambda x: mp.sqrt(x)*mp.log(x)/(1+x**2), [0, 1, mp.inf])
Jn = mp.quad(lambda x: mp.sqrt(x)/(1+x**2), [0, 1, mp.inf])
print("   numeric I2 =", I2n, " pi^2/(2 sqrt2) =", mp.pi**2/(2*mp.sqrt(2)))
print("   numeric J  =", Jn, " pi/sqrt2 =", mp.pi/mp.sqrt(2))
# cross-check via Mellin: d/ds (pi/2)/sin(pi s/2) at s=3/2
s = sp.symbols('s')
print("   Mellin-derivative check:", sp.nsimplify(sp.diff(sp.pi/2/sp.sin(sp.pi*s/2), s).subs(s, sp.Rational(3, 2))))
