import sympy as sp
import mpmath as mp
x, xi = sp.symbols('x xi', real=True); K = sp.symbols('K', positive=True)
C = sp.symbols('C')
L, R = C*sp.exp(K*(x-xi)), C*sp.exp(-K*(x-xi))
c = sp.solve(sp.Eq((sp.diff(R, x)-sp.diff(L, x)).subs(x, xi), 1), C)
print("C from unit jump:", c); assert sp.simplify(c[0]+1/(2*K)) == 0
# weak form: int G (phi''-k^2 phi) dx = phi(xi); k negative as well
G = lambda u, k: -mp.exp(-abs(k)*abs(u))/(2*abs(k))
for k in (1.3, -0.7):
    for z in (0.4, -1.1):
        phi = lambda t: mp.exp(-t*t)*(1+t)
        g = lambda t: G(t-z, k)*(mp.diff(phi, t, 2)-k*k*phi(t))
        val = mp.quad(g, [-10, -4, z, 4, 10]); assert abs(val-phi(z)) < 1e-9
print("weak form L G = delta: ok for k=1.3,-0.7")
# solution formula with a source S, including the boundary conditions
S = lambda t: 1/(1+t*t)          # continuous, tends to 0
def y(a, k):
    f = lambda u: G(u, k)*S(a-u)
    return mp.quad(f, [-60, -10, -3, 0, 3, 10, 60])
k = 1.3; h = mp.mpf('0.02')
for a in (0.3, -1.7):
    y2 = (-y(a+2*h, k)+16*y(a+h, k)-30*y(a, k)+16*y(a-h, k)-y(a-2*h, k))/(12*h*h)
    r = y2-k*k*y(a, k)-S(a); print("residual at", a, mp.nstr(r, 3)); assert abs(r) < 1e-4
vals = [y(a, k) for a in (-200, -50, 50, 200)]
print("y at -200,-50,50,200:", [mp.nstr(v, 4) for v in vals]); assert abs(vals[0]) < 2e-5 and abs(vals[3]) < 2e-5
print("PASS")
