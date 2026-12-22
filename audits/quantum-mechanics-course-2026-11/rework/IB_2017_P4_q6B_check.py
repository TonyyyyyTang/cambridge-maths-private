"""Blind audit check, IB 2017 P4 q6B."""
import sympy as sp, mpmath as mp
k, q, kap = sp.symbols('k q kappa', positive=True); a = sp.symbols('a', real=True)
B, C = sp.symbols('B C')
I = sp.I
# E > V0
s = sp.solve([sp.exp(I*k*a)+B*sp.exp(-I*k*a)-C*sp.exp(I*q*a),
              I*k*(sp.exp(I*k*a)-B*sp.exp(-I*k*a))-I*q*C*sp.exp(I*q*a)], [B, C], dict=True)[0]
assert sp.simplify(s[B]-(k-q)/(k+q)*sp.exp(2*I*k*a)) == 0
assert sp.simplify(s[C]-2*k/(k+q)*sp.exp(I*(k-q)*a)) == 0
Rr, Tt = ((k-q)/(k+q))**2, q/k*(2*k/(k+q))**2
assert sp.simplify(Rr+Tt-1) == 0
# E < V0
s = sp.solve([sp.exp(I*k*a)+B*sp.exp(-I*k*a)-C*sp.exp(-kap*a),
              I*k*(sp.exp(I*k*a)-B*sp.exp(-I*k*a))+kap*C*sp.exp(-kap*a)], [B, C], dict=True)[0]
assert sp.simplify(s[B]-(k-I*kap)/(k+I*kap)*sp.exp(2*I*k*a)) == 0
assert sp.simplify((k-I*kap)/(k+I*kap)*(k+I*kap)/(k-I*kap)) == 1
# E = V0
s = sp.solve([sp.exp(I*k*a)+B*sp.exp(-I*k*a)-C, sp.exp(I*k*a)-B*sp.exp(-I*k*a)], [B, C], dict=True)[0]
assert sp.simplify(s[B]-sp.exp(2*I*k*a)) == 0
E, V = sp.symbols('E V', positive=True)
RE = ((sp.sqrt(E)-sp.sqrt(E-V))/(sp.sqrt(E)+sp.sqrt(E-V)))**2
for e in (sp.Rational(11, 10), 2, 7):
    assert abs(sp.N(RE.subs({E: e, V: 1})-(1/(sp.sqrt(E)+sp.sqrt(E-1))**4).subs(E, e))) < 1e-12
assert sp.limit(RE.subs(V, 1), E, 1, '+') == 1
assert sp.limit(RE.subs(V, 1)*E**2, E, sp.oo) == sp.Rational(1, 16)
# independent check: integrate psi''=2(V-E)psi (hbar=m=1) through a steep smooth step
mp.mp.dps = 15
def Rnum(e, w=0.01):
    qq = mp.sqrt(2*(e-1)); kk = mp.sqrt(2*e)
    x = mp.mpf('0.2'); n = 4000; h = -2*x/n
    y = [mp.e**(1j*qq*x), 1j*qq*mp.e**(1j*qq*x)]
    F = lambda x, y: [y[1], 2*(0.5*(1+mp.tanh(x/w))-e)*y[0]]
    for _ in range(n):
        k1 = F(x, y); k2 = F(x+h/2, [y[j]+h/2*k1[j] for j in (0, 1)])
        k3 = F(x+h/2, [y[j]+h/2*k2[j] for j in (0, 1)]); k4 = F(x+h, [y[j]+h*k3[j] for j in (0, 1)])
        y = [y[j]+h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]) for j in (0, 1)]; x += h
    p = (y[0]+y[1]/(1j*kk))/2; m = (y[0]-y[1]/(1j*kk))/2
    return abs(m/p)**2
for e in (1.2, 2.0):
    num, ex = Rnum(e), float(RE.subs({E: sp.Float(e), V: 1}))
    print("E/V0 =", e, " R numeric (steep smooth step) =", mp.nstr(num, 6), " formula =", round(ex, 6))
    assert abs(num-ex) < 0.01*ex
print("PASS: R=((k-q)/(k+q))^2 for E>V0, R=1 for E<=V0, R+T=1, limits 1 and V0^2/(16E^2)")
