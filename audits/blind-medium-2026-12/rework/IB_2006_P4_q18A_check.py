"""Sloshing modes in a square tank: finite-difference spectrum and O(eps^2) residual in the exact conditions."""
import numpy as np, sympy as sp
import scipy.sparse as ss, scipy.sparse.linalg as sl
from scipy.linalg import eig
a, h, g = 1.0, 0.4, 9.81
def lap1(N, d):   # cell-centred Neumann second difference
    A = ss.diags([np.ones(N-1), -2*np.ones(N), np.ones(N-1)], [-1, 0, 1]).tolil()
    A[0, 0] = A[-1, -1] = -1; return A.tocsr()/d**2
def freqs(N, Nz):
    dx, dz = a/N, h/Nz; I = ss.identity(N)
    L2 = ss.kron(lap1(N, dx), I)+ss.kron(I, lap1(N, dx))
    A = ss.kron(L2, ss.identity(Nz))+ss.kron(ss.identity(N*N), lap1(Nz, dz))
    e = np.zeros(Nz); e[-1] = 1
    T = ss.kron(ss.identity(N*N), ss.csr_matrix(e.reshape(-1, 1))).tocsc()
    # surface value P: flux (P-phi_top)/(dz/2) enters the top cell
    M = (A-T@T.T*(2/dz**2)).tocsc(); S = sl.splu(M).solve((-2/dz**2*T).toarray())
    DtN = (np.eye(N*N)-T.T@S)*(2/dz)       # P -> phi_z at z=0, eigenvalue omega^2/g
    return np.sort(np.linalg.eigvals(DtN).real)*g
num = freqs(20, 40)
ks = sorted(np.pi/a*np.hypot(m, n) for m in range(20) for n in range(20))
th = np.array([g*k*np.tanh(k*h) for k in ks])
print("omega^2 numerical", np.round(num[:9], 3)); print("omega^2 formula  ", np.round(th[:9], 3))
assert abs(num[0]) < 1e-6 and np.all(abs(num[1:9]/th[1:9]-1) < 0.02)
x, y, z, t, E = sp.symbols('x y z t epsilon', real=True)
k = sp.pi*sp.sqrt(5); w = sp.sqrt(g*k*sp.tanh(k*h))
zeta = E*sp.cos(sp.pi*x)*sp.cos(2*sp.pi*y)*sp.cos(w*t)
phi = -E*w/(k*sp.sinh(k*h))*sp.cos(sp.pi*x)*sp.cos(2*sp.pi*y)*sp.cosh(k*(z+h))*sp.sin(w*t)
assert sp.simplify(sum(sp.diff(phi, s, 2) for s in (x, y, z))) == 0
assert all(sp.simplify(q) == 0 for q in (phi.diff(x).subs(x, 0), phi.diff(x).subs(x, 1), phi.diff(y).subs(y, 0), phi.diff(y).subs(y, 1), phi.diff(z).subs(z, -h)))
kin = zeta.diff(t)+phi.diff(x)*zeta.diff(x)+phi.diff(y)*zeta.diff(y)-phi.diff(z)
dyn = phi.diff(t)+sum(phi.diff(s)**2 for s in (x, y, z))/2+g*z
for name, ex in (("kinematic", kin), ("dynamic", dyn)):
    r = [abs(sp.N(ex.subs(z, zeta).subs({x: .23, y: .31, t: .17, E: e}), 30)) for e in (sp.Rational(1,1000), sp.Rational(1,2000))]
    print(name, "exact-condition residual ratio on halving eps:", float(r[0]/r[1])); assert abs(r[0]/r[1]-4) < 0.05
