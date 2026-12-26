import sympy as sp, numpy as np
from math import comb
r, th = sp.symbols('r theta', positive=True)
for n in range(6):
    for R in (r**n, r**(-n-1)):
        f = R*sp.legendre(n, sp.cos(th))
        L = sp.diff(r**2*sp.diff(f, r), r)/r**2 + sp.diff(sp.sin(th)*sp.diff(f, th), th)/(r**2*sp.sin(th))
        assert sp.simplify(L) == 0
print("separated modes harmonic for n=0..5")
# units sigma/(2 eps0)=1: direct Coulomb integral = mean over phi of 1/distance
def direct(R, t, N=20000):
    p = 2*np.pi*np.arange(N)/N
    return np.mean(1/np.sqrt(R*R+1-2*R*np.sin(t)*np.cos(p)))
def series(R, t, M=400):
    x = np.cos(t); P = [1.0, x]
    for k in range(1, 2*M): P.append(((2*k+1)*x*P[k]-k*P[k-1])/(k+1))
    return sum((-1)**m*comb(2*m, m)/4**m*(R**(2*m) if R < 1 else R**(-2*m-1))*P[2*m] for m in range(M))
for R in (.2,.7,.95,1.05,1.5,4):
    for t in (0,.4,1.2,np.pi/2,2.5,np.pi):
        assert abs(direct(R,t)-series(R,t)) < 1e-8, (R,t)
print("series = direct Coulomb integral at 36 points; e.g. r=.7,theta=1.2:", direct(.7,1.2), series(.7,1.2))
for z in (0,.5,-2,3): assert abs(direct(abs(z), 0 if z>=0 else np.pi)-1/np.sqrt(1+z*z)) < 1e-12
print("axis formula confirmed")
