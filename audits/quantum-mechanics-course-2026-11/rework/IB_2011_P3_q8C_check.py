import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
m, h, E, U = sp.symbols('m hbar E U', positive=True)
R, T = sp.symbols('R T')
k = sp.sqrt(2*m*E)/h
s = sp.solve([1+R-T, sp.I*k*T-sp.I*k*(1-R)-2*m*U/h**2*T], [R, T], dict=True)[0]
al = m*U/(h**2*k)
assert sp.simplify(s[T]-1/(1+sp.I*al)) == 0 and sp.simplify(s[R]+sp.I*al/(1+sp.I*al)) == 0
PR = sp.simplify(s[R]*sp.conjugate(s[R])); PT = sp.simplify(s[T]*sp.conjugate(s[T]))
assert sp.simplify(PR-m*U**2/(m*U**2+2*h**2*E)) == 0
assert sp.simplify(PT-2*h**2*E/(m*U**2+2*h**2*E)) == 0
assert sp.simplify(PR+PT-1) == 0
# independent: narrow square barrier (width w, height U/w) integrated numerically, hbar=m=1
for En, Un in ((.5, 1.), (2., .7), (.3, 2.)):
    q, w = np.sqrt(2*En), 1e-4
    f = lambda t, v: [v[1], 2*(Un/w-En)*v[0]]
    sol = solve_ivp(f, (w, 0), [np.exp(1j*q*w), 1j*q*np.exp(1j*q*w)], rtol=1e-10, atol=1e-12)
    p, dp = sol.y[:, -1]; inc, ref = (p+dp/(1j*q))/2, (p-dp/(1j*q))/2
    d = Un**2+2*En
    assert abs(abs(ref/inc)**2-Un**2/d) < 1e-3 and abs(1/abs(inc)**2-2*En/d) < 1e-3
print("PASS IB_2011_P3_q8C")
