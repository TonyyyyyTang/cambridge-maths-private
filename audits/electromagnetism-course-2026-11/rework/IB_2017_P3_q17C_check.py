import numpy as np, sympy as sp
rng = np.random.default_rng(1)
def pot(x, qs): return sum(q/np.linalg.norm(x-c, axis=-1) for q, c in qs)
def dirs(n):
    v = rng.normal(size=(n, 3)); return v/np.linalg.norm(v, axis=1)[:, None]

# (i) zero set is the sphere, encloses only the smaller charge
for _ in range(50):
    x1, x2 = rng.normal(size=3), rng.normal(size=3)
    q1 = rng.uniform(1, 3)*rng.choice([-1, 1]); lam = rng.uniform(.05, .95); q2 = -lam*q1
    D = np.linalg.norm(x1-x2)
    c, R = (x2-lam**2*x1)/(1-lam**2), lam*D/(1-lam**2)
    n = dirs(50)
    assert np.max(abs(pot(c+R*n, [(q1, x1), (q2, x2)]))) < 1e-8*abs(q1)/(lam*D)*1e3
    assert np.linalg.norm(c-x2) < R < np.linalg.norm(c-x1)
    assert np.all(np.sign(pot(c+.999*R*n, [(q1, x1), (q2, x2)])) == np.sign(q2))
    assert np.all(np.sign(pot(c+1.001*R*n, [(q1, x1), (q2, x2)])) == np.sign(q1))

# (ii) force recomputed from the induced surface charge (independent of the image force)
def force_surface(q, a, P, nmu=400):          # 1/(4 pi eps0) = 1, so sigma = E_r/(4 pi)
    mu, w = np.polynomial.legendre.leggauss(nmu)
    s2 = a*a+P*P-2*a*P*mu
    Qi, Pi = -q*a/P, a*a/P
    s2i = a*a+Pi*Pi-2*a*Pi*mu
    Er = q*(a-P*mu)/s2**1.5+Qi*(a-Pi*mu)/s2i**1.5
    sig = Er/(4*np.pi)
    assert np.allclose(sig, -q*(P*P-a*a)/(4*np.pi*a*s2**1.5))
    dA = 2*np.pi*a*a*w
    assert abs(np.sum(sig*dA)-Qi) < 1e-10
    return q*np.sum(sig*dA*(P-a*mu)/s2**1.5)
for q, a, P in ((1., 1., 2.), (-2., 1., 1.5), (3., 2., 7.)):
    F = -q*q*a*P/(P*P-a*a)**2
    assert abs(force_surface(q, a, P)-F) < 1e-9*abs(F)

a, P, q = sp.symbols('a P q', positive=True)
assert sp.simplify(q*(-q*a/P)/(P-a**2/P)**2+q**2*a*P/(P**2-a**2)**2) == 0
th = sp.symbols('theta', real=True)
s = a**2+P**2-2*a*P*sp.cos(th); si = a**2+a**4/P**2-2*a*(a**2/P)*sp.cos(th)
assert sp.simplify(si-a**2/P**2*s) == 0
print("PASS IB_2017_P3_q17C: Apollonius sphere, image q'=-qa/p at a^2 p/p^2, force -q^2 a p/(4 pi eps0 (p^2-a^2)^2)")
