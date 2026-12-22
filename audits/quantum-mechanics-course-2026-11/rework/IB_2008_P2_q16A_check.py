"""Checks for IB/2008/P2/q16A (blind audit rework)."""
import numpy as np, sympy as sp

rng = np.random.default_rng(2)
def herm(n):
    M = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)); return (M+M.conj().T)/2
ev = lambda M, v: np.vdot(v, M@v)
for _ in range(300):
    n = int(rng.integers(2, 7)); A, B = herm(n), herm(n)
    v = rng.normal(size=n)+1j*rng.normal(size=n); v /= np.linalg.norm(v)
    C = A@B-B@A; a2, b2, c = ev(A@A, v).real, ev(B@B, v).real, ev(C, v)
    assert abs(c.real) < 1e-10                      # <[A,B]> is imaginary
    l = rng.normal()                                 # norm expansion
    assert abs(np.linalg.norm((A+1j*l*B)@v)**2-(a2+(1j*l*c).real+l*l*b2)) < 1e-9
    assert a2*b2 >= abs(c)**2/4-1e-10
    dA = np.sqrt(a2-ev(A, v).real**2); dB = np.sqrt(b2-ev(B, v).real**2)
    assert dA*dB >= abs(c)/2-1e-10
# degenerate case <B^2>=0, i.e. B psi = 0: the commutator expectation vanishes
for _ in range(20):
    A, B = herm(4), herm(4); v = np.eye(4)[0].astype(complex); Q = np.eye(4)-np.outer(v, v)
    B = Q@B@Q; assert abs(ev(A@B-B@A, v)) < 1e-12
# saturation by spin-1/2: sigma_x, sigma_y in spin up
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); u = np.array([1, 0], complex)
assert abs(ev(sx@sx, u).real*ev(sy@sy, u).real-abs(ev(sx@sy-sy@sx, u))**2/4) < 1e-14

x = sp.symbols('x', real=True); hb, m, w, s = sp.symbols('hbar m omega s', positive=True)
f = sp.Function('f')(x); p = lambda g: -sp.I*hb*sp.diff(g, x)
assert sp.simplify(x*p(f)-p(x*f)-sp.I*hb*f) == 0
def H(psi):
    I = lambda g: sp.integrate(sp.simplify(g), (x, -sp.oo, sp.oo))
    N = I(psi**2)
    return sp.simplify((I(hb**2*sp.diff(psi, x)**2)/(2*m)+m*w**2*I(x**2*psi**2)/2)/N)
g = H(sp.exp(-x**2/(2*s)))                           # trial width s
assert sp.simplify(g-(hb**2/(4*m*s)+m*w**2*s/4)) == 0
assert sp.simplify(g-hb*w/2-(hb-m*w*s)**2/(4*m*s)) == 0   # >= hbar w/2, equality s=hbar/(m w)
assert sp.simplify(H(x*sp.exp(-m*w*x**2/(2*hb)))-3*hb*w/2) == 0
print("PASS: norm expansion, product inequality, uncertainty relation, degenerate case, [x,p]=i hbar, <H> >= hbar omega/2 attained by the Gaussian")
