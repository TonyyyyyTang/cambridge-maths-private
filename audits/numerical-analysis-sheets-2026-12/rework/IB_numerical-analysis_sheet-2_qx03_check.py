"""Blind audit check: 3-step Adams-Bashforth coefficients."""
import math
import sympy as sp
b = sp.symbols('b0:3'); x = sp.symbols('x'); H = sp.Rational
# (i) order conditions: exact for y=t^k, k=1..3 (h=1, t_n=0)
eqs = [3**k - 2**k - sum(k*b[m]*(sp.Integer(m)**(k-1)) for m in range(3)) for k in (1, 2, 3)]
sol = sp.solve(eqs, b, dict=True); assert len(sol) == 1; s = sol[0]
print('order conditions:', s)
# (ii) integrate Lagrange cardinal polynomials over [2,3]
lag = [sp.integrate(sp.prod([(x-j)/sp.Integer(i-j) for j in range(3) if j != i]), (x, 2, 3)) for i in range(3)]
print('Lagrange integrals:', lag)
assert lag == [s[v] for v in b] == [H(5, 12), H(-4, 3), H(23, 12)]
# (iii) order exactly 3
c4 = (81-16 - 4*sum(lag[m]*sp.Integer(m)**3 for m in range(3)))/sp.factorial(4)
print('error constant:', c4); assert c4 == H(3, 8)
# (iv) global convergence on y' = -2ty^2, y=1/(1+t^2), exact starting values
def err(N):
    h = 2/N; f = lambda t, y: -2*t*y*y; ex = lambda t: 1/(1+t*t)
    y = [ex(m*h) for m in range(3)]; c = [float(v) for v in lag]
    for n in range(N-2):
        y.append(y[-1] + h*sum(c[m]*f((n+m)*h, y[n+m]) for m in range(3)))
    return abs(y[N]-ex(2))
r = [math.log2(err(N)/err(2*N)) for N in (100, 200, 400)]
print('observed orders:', [round(v, 3) for v in r]); assert abs(r[-1]-3) < .1
print('ALL OK')
