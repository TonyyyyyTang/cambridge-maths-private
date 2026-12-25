"""Quadrature tests of Green's third identity (ellipse, non-harmonic u) and of the disc Green function."""
import numpy as np
from numpy.polynomial.legendre import leggauss
rng = np.random.default_rng(1)

# Third identity on the ellipse x=a cos t, y=b sin t with u = x^3 y + e^x cos(2y) + x^2 (not harmonic)
a, b = 1.7, 0.9
u  = lambda x, y: x**3*y + np.exp(x)*np.cos(2*y) + x**2
ux = lambda x, y: 3*x**2*y + np.exp(x)*np.cos(2*y) + 2*x
uy = lambda x, y: x**3 - 2*np.exp(x)*np.sin(2*y)
lap = lambda x, y: 6*x*y - 3*np.exp(x)*np.cos(2*y) + 2
p = np.array([0.6, -0.3]); assert (p[0]/a)**2 + (p[1]/b)**2 < 1
N = 1200; t = 2*np.pi*np.arange(N)/N; w = 2*np.pi/N
x, y = a*np.cos(t), b*np.sin(t); nx, ny = b*np.cos(t), a*np.sin(t)   # n dl = (nx,ny) dt
dx, dy = x-p[0], y-p[1]; r2 = dx**2+dy**2
G2 = np.log(r2)/(4*np.pi)
bd = np.sum(u(x, y)*(dx*nx+dy*ny)/(2*np.pi*r2) - G2*(ux(x, y)*nx+uy(x, y)*ny))*w
# area integral in polars about p (removes the log singularity)
c, s = np.cos(t), np.sin(t)
A = (c/a)**2+(s/b)**2; Bq = p[0]*c/a**2+p[1]*s/b**2; C = (p[0]/a)**2+(p[1]/b)**2-1
R = (-Bq+np.sqrt(Bq**2-A*C))/A
g, gw = leggauss(80); area = 0
for xi, wi in zip((g+1)/2, gw/2):
    q = xi**2                      # rho = R q smooths rho log rho at 0
    rho = R*q
    area += wi*2*xi*w*np.sum(R*rho*np.log(rho)/(2*np.pi)*lap(p[0]+rho*c, p[1]+rho*s))
err = abs(area+bd-u(*p)); print("third identity error", err); assert err < 1e-6

# Disc Green function
def G(r, r0):
    m = np.linalg.norm(r0); rs = r0/m**2
    return np.log(np.linalg.norm(r-r0, axis=-1)/(m*np.linalg.norm(r-rs, axis=-1)))/(2*np.pi)
mx = 0
for _ in range(200):
    r, r0 = rng.normal(size=2), rng.normal(size=2)
    L = lambda a_, b_: np.linalg.norm(a_/np.linalg.norm(a_)-b_*np.linalg.norm(a_))
    mx = max(mx, abs(L(r, r0)-L(r0, r)))
print("vector identity max error", mx); assert mx < 1e-12
circ = np.stack([np.cos(t), np.sin(t)], 1)
f = lambda X, Y: np.exp(X)*np.cos(Y) + X**3-3*X*Y**2 + 2*X*Y      # harmonic
for r0 in (np.array([0.3, 0.5]), np.array([-0.7, 0.1]), np.array([1e-6, 0.])):
    assert np.max(abs(G(circ, r0))) < 1e-9
    h = 1e-4
    dG = (G(circ*(1+h), r0)-G(circ*(1-h), r0))/(2*h)
    val = np.sum(f(circ[:, 0], circ[:, 1])*dG)*w
    # Laplacian of G in the interior, away from r0
    z = np.array([-0.2, -0.45]); k = 1e-3; e = np.eye(2)*k
    lapG = sum(G(z+e[i], r0)+G(z-e[i], r0)-2*G(z, r0) for i in (0, 1))/k**2
    print("r0", r0, "formula error", abs(val-f(*r0)), "lap G", lapG)
    assert abs(val-f(*r0)) < 1e-5 and abs(lapG) < 1e-4
