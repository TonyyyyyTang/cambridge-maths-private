"""Blind audit check for IB/2024/P3/q13F (Claude Opus 5.5 fresh auditor).
Numerical sanity checks of the argument-principle/Rouche arguments; they
supplement, not replace, the proofs in IB_2024_P3_q13F.md."""
import numpy as np
import sympy as sp

def wind(fun, dfun, N=20000, r=1.0):
    t = np.linspace(0, 2*np.pi, N, endpoint=False)
    z = r*np.exp(1j*t)
    dz = 1j*z*(2*np.pi/N)
    return np.sum(dfun(z)/fun(z)*dz)/(2j*np.pi)

# 1. Winding number of the unit circle about points inside/outside.
for w in [0, 0.3+0.4j, 0.99j, 1.5, -2+1j]:
    n = wind(lambda z: z - w, lambda z: np.ones_like(z))
    print("winding of |z|=1 about", w, "=", np.round(n.real, 8))

# 2. Part (f image contains D): example f(z)=3z^2+z/2+1/2 (|f|>=2>=1 on |z|=1, f(0)=1/2).
f  = lambda z: 3*z**2 + z/2 + 0.5
df = lambda z: 6*z + 0.5
tt = np.linspace(0, 2*np.pi, 100001)
print("min |f| on |z|=1:", np.abs(f(np.exp(1j*tt))).min())
rng = np.random.default_rng(1)
ok = True
for _ in range(2000):
    w = np.sqrt(rng.random())*np.exp(2j*np.pi*rng.random())
    roots = np.roots([3, 0.5, 0.5 - w])
    inside = np.sum(np.abs(roots) < 1)
    nz = wind(lambda z: f(z) - w, df, N=4000)
    if inside < 1 or abs(nz - inside) > 1e-6 or round(nz.real) != 2:
        ok = False
print("every sampled w in D has a preimage in D, and #zeros(f-w in D) = #zeros(f in D) = 2:", ok)

# 3. Part (g'/g simple pole => residue is an integer k, h = z^-k g has h'/h removable).
z = sp.symbols('z')
for g in [(1+z)*sp.exp(z)/z**2, z**3*sp.cos(z)+0*z, sp.exp(z)*z**-5*(2-z)]:
    L = sp.simplify(sp.diff(g, z)/g)
    k = sp.residue(L, z, 0)
    order = -sp.series(L, z, 0, 2).removeO().as_leading_term(z).as_coeff_exponent(z)[1]
    h = z**(-k)*g
    Lh = sp.simplify(sp.diff(h, z)/h)
    lim = sp.limit(Lh, z, 0)
    print("g =", g, "| residue k of g'/g =", k, "| pole order", order,
          "| lim_{z->0} h'/h =", lim, "(finite => removable)")
# numerical residue integral for an essential-singularity-free but non-meromorphic-looking example
gnum = lambda zz: (1+zz)*np.exp(zz)/zz**2
dgnum = lambda zz: np.exp(zz)/zz**2*(1+zz) * (1/(1+zz) + 1 - 2/zz)
print("(1/2 pi i) int_{|z|=1/2} g'/g =", np.round(wind(gnum, dgnum, r=0.5), 8))
