"""Normalising map, chain condition, tangency circle, porism, and the degenerate cases."""
import numpy as np
rng = np.random.default_rng(0)
def circ(z1, z2, z3):
    w = (z3-z1)/(z2-z1)
    c = z1+(z2-z1)*(w-abs(w)**2)/(w-w.conjugate())
    return c, abs(c-z1)
def img(T, C):
    c, r = C
    return circ(*[T(c+r*np.exp(1j*t)) for t in (0.3, 2.1, 4.4)])
def tang(C, D):
    d = abs(C[0]-D[0]); return min(abs(d-C[1]-D[1]), abs(d-abs(C[1]-D[1])))
def crossing(C, D):   # meet in two points
    d = abs(C[0]-D[0]); return abs(C[1]-D[1])+1e-7 < d < C[1]+D[1]-1e-7
# 1. {Re z=0} and |z-c|=r go to concentric circles
for _ in range(100):
    c = rng.uniform(1, 4); r = c*rng.uniform(.05, .95); p = np.sqrt(c*c-r*r)
    T = lambda z: (z-p)/(z+p)
    z = c+r*np.exp(1j*rng.uniform(0, 7, 20)); y = 1j*rng.normal(size=20)*5
    assert np.allclose(abs(T(y)), 1) and np.allclose(abs(T(z))**2, (c-p)/(c+p))
# 2-4. chains, transported by a random Moebius map to nonconcentric A,B
def setup(n):
    s = np.sin(np.pi/n); return (1+s)/(1-s)
for n in range(3, 12):
    R = setup(n)
    S = lambda t: ((R+1)/2*np.exp(1j*t), (R-1)/2)
    for _ in range(20):
        q = rng.uniform(1.5*R, 4*R)*np.exp(1j*rng.uniform(0, 7)) if rng.random() < .5 else rng.uniform(0, .8)*np.exp(1j*rng.uniform(0, 7))
        T = lambda w: 1/(w-q)
        A, B = img(T, (0, 1)), img(T, (0, R))
        for t0 in rng.uniform(0, 7, 2):
            X = [img(T, S(t0+2*np.pi*k/n)) for k in range(n+1)]
            assert all(tang(X[k], A) < 1e-8 and tang(X[k], B) < 1e-8 and tang(X[k], X[k+1]) < 1e-8 for k in range(n))
            assert tang(X[n], X[0]) < 1e-8 and abs(X[n][0]-X[0][0]) < 1e-8
            P = [T(np.sqrt(R)*np.exp(1j*(t0+np.pi*(2*k+1)/n))) for k in range(n)]
            for k in range(n):  # the claimed points really lie on both neighbours
                for C in (X[k], X[k+1]): assert abs(abs(P[k]-C[0])-C[1]) < 1e-8
            c, r = circ(*P[:3]); assert max(abs(abs(p-c)-r) for p in P) < 1e-7
print("PASS normalisation, chains n=3..11, common circle, closure from arbitrary start")
# n=2: two neighbouring circles always satisfy (1),(2), and the 'next' circle differs from the first
R = 3.; A, B = (0, 1.), (0, R); S = lambda t: ((R+1)/2*np.exp(1j*t), (R-1)/2); al = np.arcsin((R-1)/(R+1))
X0, X1, X2 = S(0), S(2*al), S(4*al)
assert max(tang(X0, X1), tang(X1, X2), tang(X0, A), tang(X0, B)) < 1e-12 and abs(X2[0]-X0[0]) > 1
print("n=2: literal constellation exists on R=3; onward third circle != first")
# surrounding circle (separates A from B): meets small circles properly except at angles 0,pi
G = ((R-1)/2+0j, (R+1)/2)
assert max(tang(G, A), tang(G, B), tang(G, S(0)), tang(G, S(np.pi))) < 1e-12
assert all(crossing(G, S(t)) for t in np.linspace(.01, np.pi-.01, 200))
print("surrounding circle: tangent to in-between circles only at angle 0 or pi")
# collinear tangency points
A, B = (-2+0j, 1.), (2+0j, 1.); X = [(0j, 3.), (1.5j, 1.5), (-1.5j, 1.5)]
assert max(tang(x, y) for x in X for y in (A, B)) < 1e-12 and max(tang(X[i], X[i-1]) for i in range(3)) < 1e-12
print("example with tangency points 3i, 0, -3i (collinear): verified")
print("PASS")
