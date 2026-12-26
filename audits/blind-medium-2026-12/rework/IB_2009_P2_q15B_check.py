"""Modal energies computed by quadrature of the initial velocity, compared with the formula."""
import numpy as np
from scipy.integrate import quad
L, rho, v, c = 2.3, 1.7, 0.9, 3.1
def frac(n, l, a): return 8*L/(n**2*np.pi**2*a)*np.sin(n*np.pi*l/L)**2*np.sin(n*np.pi*a/(2*L))**2
for l, a in [(L/3, L/10), (0.7, 0.5), (1.9, 0.6)]:
    E = 0.5*rho*a*v**2
    for n in range(1, 25):
        q = 2/L*quad(lambda x: v*np.sin(n*np.pi*x/L), l-a/2, l+a/2, epsabs=1e-13)[0]  # velocity amplitude
        B = q*L/(n*np.pi*c)
        t = 0.37; w = n*np.pi*c/L; T = rho*c**2
        KE = 0.5*rho*(B*w*np.cos(w*t))**2*L/2; PE = 0.5*T*(B*n*np.pi/L*np.sin(w*t))**2*L/2
        assert abs((KE+PE)/E - frac(n, l, a)) < 1e-11
    N = np.arange(1, 2_000_001); s = frac(N, l, a).sum(); assert abs(s-1) < 1e-5, s
N = range(1, 201)
z = [n for n in N if frac(n, L/3, L/10) < 1e-25]
assert z == [n for n in N if n % 3 == 0 or n % 20 == 0]
print("PASS: fractions match quadrature, sum to 1; unexcited modes n<=60:", [n for n in z if n <= 60])
