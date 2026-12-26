"""Oscillating plates: time-stepped diffusion equation and BVP against the formulae in (a), (b), (c)."""
import numpy as np
from scipy.linalg import solve_banded
U, L, nu = 1.4, 0.8, 0.3
def ub(yh, wt, D):
    P, M = D*(1+yh), D*(1-yh); den = np.cosh(2*D)-np.cos(2*D)
    return U*(np.cos(wt)*(np.cosh(P)*np.cos(M)-np.cosh(M)*np.cos(P))+np.sin(wt)*(np.sinh(P)*np.sin(M)-np.sinh(M)*np.sin(P)))/den
def fa(yh, D): return np.sinh((1+1j)*D*yh)/np.sinh((1+1j)*D)
yh = np.linspace(-1, 1, 201)
for D in (0.3, 1.0, 3.0, 7.0):
    for wt in np.linspace(0, 6, 9):
        assert np.max(abs(ub(yh, wt, D)-(U*fa(yh, D)*np.exp(1j*wt)).real)) < 1e-11
print("(b) = Re[U f e^{iwt}] with f from (a): OK")
for D in (0.6, 1.5, 3.0):     # Crank-Nicolson from a linear profile, run until periodic
    w = 2*nu*D*D/L**2; T = 2*np.pi/w; n = 400; y = np.linspace(-L, L, n+1); dy = y[1]-y[0]
    nper = int(np.ceil(12*L*L/nu/np.pi**2*4/T))+1; ns = 800; dt = T/ns; r = nu*dt/(2*dy*dy)
    B = np.zeros((3, n+1)); B[1] = 1+2*r; B[0, 2:] = -r; B[2, :-2] = -r; B[1, 0] = B[1, -1] = 1
    u = U*y/L   # compatible start: a jump at the walls makes Crank-Nicolson ring
    for j in range(1, nper*ns+ns//3+1):
        b = u.copy(); b[1:-1] += r*(u[2:]-2*u[1:-1]+u[:-2]); b[-1] = U*np.cos(w*j*dt); b[0] = -b[-1]
        u = solve_banded((1, 1), B, b)
    err = np.max(abs(u-ub(y/L, w*j*dt, D))); print(f"PDE simulation Delta={D}: max error {err:.1e}"); assert err < 2e-4
for D in (0.2, 0.1, 0.05):
    e = np.max(abs(fa(yh, D)-yh)); e2 = np.max(abs(fa(yh, D)-yh*(1+1j*D*D*(yh**2-1)/3)))
    print(f"(c) Delta={D}: |f-yhat|/Delta^2={e/D**2:.5f}  second-order error/Delta^4={e2/D**4:.5f}")
