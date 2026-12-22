"""Blind audit check: IB/2026/P2/q10F.
Unit disc, Euclidean norm, two test maps with simple zeros at (+-1/2, 0):
 A: (x^2-y^2-1/4, 2xy)  N(f)=2     B: (x^2-1/4, y)  N(f)=0.
Constants from the written proof: r=1/8, M=1, delta=min(m, 1/(4M), r/(2M))."""
import numpy as np
rng = np.random.default_rng(20261222)
fs = {
 'A': (lambda x, y: np.array([x*x - y*y - .25, 2*x*y]),
       lambda x, y: np.array([[2*x, -2*y], [2*y, 2*x]]), 2),
 'B': (lambda x, y: np.array([x*x - .25, y + 0*x]),
       lambda x, y: np.array([[2*x, 0*x], [0*x, 1 + 0*x]]), 0)}
Z = [np.array([.5, 0.]), np.array([-.5, 0.])]
r = 1/8
g1 = np.linspace(-1, 1, 1201); GX, GY = np.meshgrid(g1, g1)
disc = GX**2 + GY**2 <= 1
op = lambda M: np.linalg.norm(M, 2)
def ball(c, k=4000):
    rho = r*np.sqrt(rng.random(k)); th = 2*np.pi*rng.random(k)
    return np.stack([c[0] + rho*np.cos(th), c[1] + rho*np.sin(th)], 1)
def zeros(f, J):
    out = []
    for x0 in np.linspace(-1, 1, 17):
        for y0 in np.linspace(-1, 1, 17):
            p = np.array([x0, y0])
            for _ in range(60):
                D = J(*p)
                if abs(np.linalg.det(D)) < 1e-13: break
                s = np.linalg.solve(D, f(*p)); p = p - s
                if np.linalg.norm(p) > 50 or np.linalg.norm(s) < 1e-14: break
            if np.linalg.norm(p) < 1 and np.linalg.norm(f(*p)) < 1e-11 \
               and all(np.linalg.norm(p - q) > 1e-6 for q in out): out.append(p)
    return out
trials = 0
for name, (f, J, Nf) in fs.items():
    far = disc.copy()
    for z in Z: far &= (GX - z[0])**2 + (GY - z[1])**2 >= r*r
    m = np.sqrt((f(GX, GY)**2).sum(0))[far].min()
    assert m > .1
    delta = min(m, 1/4, r/2); assert delta == 1/16
    for z in Z:
        A = J(*z); Ai = np.linalg.inv(A); assert abs(op(Ai) - 1) < 1e-12
        pts = ball(z)
        assert max(op(Ai@(J(*p) - A)) for p in pts) <= .25 + 1e-12          # part (ii)
        # printed hypothesis sup_B |A^{-1}h| <= r/2 fails already for h = f
        s = max(np.linalg.norm(Ai@f(*p)) for p in pts)
        assert s > .74*r > r/2
    assert sum(np.sign(np.linalg.det(J(*z))) for z in Z) == Nf
    for _ in range(12):
        # p_i = a_i sin(w_i.x + c_i);  |p| <= |a|,  |Dp| <= sqrt(sum a_i^2 |w_i|^2)
        a = rng.normal(size=2); W = rng.normal(size=(2, 2))*2; c = rng.random(2)*6
        size = np.linalg.norm(a) + np.linalg.norm(a[:, None]*W)
        a *= .98*delta/size
        g = lambda x, y: f(x, y) + a*np.sin(W@np.array([x, y]) + c)
        Jg = lambda x, y: J(x, y) + (a*np.cos(W@np.array([x, y]) + c))[:, None]*W
        zs = zeros(g, Jg)
        assert len(zs) == 2
        for z in Z: assert sum(np.linalg.norm(q - z) < r for q in zs) == 1
        assert sum(np.sign(np.linalg.det(Jg(*q))) for q in zs) == Nf
        trials += 1
print(f"PASS: {trials} perturbations with C^1 size < delta=1/16 keep N(g)=N(f) (2 and 0); printed hint hypothesis fails for h=f")
