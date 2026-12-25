import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(3)
def phi(x, y, u): return np.sum(u*(x-y)/(x+y))
def best(y, u, X):
    r = np.sqrt(u/y); o = np.argsort(-r); T = np.cumsum(np.sqrt(u*y)[o]); Y = np.cumsum(y[o])
    m = max(j for j in range(len(u)) if r[o][j]*(X+Y[j]) > T[j])
    th = T[m]/(X+Y[m]); return np.maximum(np.sqrt(u*y)/th-y, 0), m+1
nz = 0
for _ in range(300):
    n = rng.integers(2, 6); u = rng.uniform(.1, 5, n); y = rng.uniform(.05, 4, n); X = rng.uniform(.1, 6)
    x, m = best(y, u, X); nz += m < n
    assert abs(x.sum()-X) < 1e-9 and (x >= 0).all()
    Z = rng.dirichlet(np.ones(n)*rng.choice([.3, 1, 5]), 400)*X
    Z = np.vstack([Z, x+.01*(Z-x)])
    assert max(phi(z, y, u) for z in Z) <= phi(x, y, u)+1e-10
print("part (i): 300 random cases, no better allocation found;", nz, "cases had empty regions")
for _ in range(10):
    n = 4; u = rng.uniform(.1, 5, n); y = rng.uniform(.05, 4, n); X = rng.uniform(.1, 6); x, m = best(y, u, X)
    r = minimize(lambda z: -phi(z, y, u), np.ones(n)*X/n, bounds=[(0, None)]*n,
                 constraints={'type': 'eq', 'fun': lambda z: z.sum()-X}, method='SLSQP', options={'ftol': 1e-13, 'maxiter': 500})
    assert abs(-r.fun-phi(x, y, u)) < 1e-6
print("part (i): SLSQP optimum agrees in 10 cases")
for _ in range(50):
    n = 4; u = rng.uniform(.1, 5, n); X, Y = rng.uniform(.2, 6, 2); U = u.sum(); v = U*(X-Y)/(X+Y)
    xs, ys = X*u/U, Y*u/U
    assert np.allclose(best(ys, u, X)[0], xs) and np.allclose(best(xs, u, Y)[0], ys) and abs(phi(xs, ys, u)-v) < 1e-10
    for x in rng.dirichlet(np.ones(n), 20)*X: assert phi(x, best(x, u, Y)[0], u) <= v+1e-10
    for y in rng.dirichlet(np.ones(n), 20)*Y: assert phi(best(y, u, X)[0], y, u) >= v-1e-10
print("part (ii): proportional allocation is maximin and minimax, value U(X-Y)/(X+Y)")
