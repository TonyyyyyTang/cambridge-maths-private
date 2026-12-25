import numpy as np, sympy as sp
z = sp.symbols('z'); P = sp.Poly(3*z**9+8*z**6+z**5+2*z**3+1, z)
r = [complex(w) for w in P.nroots(n=20)]; m = sorted(abs(w) for w in r)
print("moduli:", ["%.4f"%x for x in m])
print("|z|<1:", sum(x<1 for x in m), " 1<|z|<2:", sum(1<x<2 for x in m), " distinct roots:", sp.gcd(P,P.diff()).degree()==0)
assert sum(x<1 for x in m)==6 and sum(1<x<2 for x in m)==3
th = np.linspace(0,2*np.pi,200001)
for R in (1,2):          # zero count by winding number, independent of the root finder
    v = np.polyval([3,0,0,8,1,0,2,0,0,1], R*np.exp(1j*th)); w = np.sum(np.angle(v[1:]/v[:-1]))/(2*np.pi)
    print("winding on |z|=%d: %.6f"%(R,w)); assert abs(w-{1:6,2:9}[R])<1e-6
# roots of p_n -> roots of p, with p of lower-degree perturbations and complex noise
rng = np.random.default_rng(0); roots = np.array([0,1,-2,1j,2-1j]); p = np.poly(roots)
q = rng.normal(size=6)+1j*rng.normal(size=6); prev=9
for n in (10**2,10**4,10**6):
    rn = np.roots(p+q/n); d = max(min(abs(rn-a)) for a in roots); print(n,"%.2e"%d); assert d<prev/10; prev=d
# Lagrange reconstruction of the limit
w = np.arange(6); zz = rng.normal(size=5)+1j*rng.normal(size=5)
L = lambda j,x: np.prod([(x-w[k])/(w[j]-w[k]) for k in range(6) if k!=j],axis=0)
assert np.allclose(sum(np.polyval(p,w[j])*L(j,zz) for j in range(6)), np.polyval(p,zz)); print("Lagrange: ok")
