import numpy as np
from scipy.integrate import quad
l, c = 1.7, 2.3
a, b = .3, 1.1
for n in range(1, 8):
    num = 2/l*quad(lambda x: np.sin(n*np.pi*x/l), a, b)[0]
    assert abs(num - 2/(n*np.pi)*(np.cos(n*np.pi*a/l)-np.cos(n*np.pi*b/l))) < 1e-12
print("sine coefficients agree with quadrature")
N = np.arange(1, 400001)
def y(x, t):  # series, Fejer-weighted
    w = 1 - N/(N[-1]+1)
    return 2/(np.pi*c)*np.sum(w/N*np.sin(N*np.pi/4)*np.sin(N*np.pi*x/l)*np.sin(N*np.pi*c*t/l))
def dal(x, t):  # d'Alembert with odd 2l-periodic images of the delta function
    s = 0
    for m in range(-6, 7):
        s += int(abs(x-(2*m*l+l/4)) < c*t) - int(abs(x-(2*m*l-l/4)) < c*t)
    return s/(2*c)
for t in np.array([.1, .37, .5, .9, 1.3, 2.2])*l/c:
    for x in np.array([.07, .2, .33, .61, .8, .94])*l:
        assert abs(y(x, t)-dal(x, t)) < 1e-4, (x, t, y(x, t), dal(x, t))
print("series = d'Alembert image solution at 36 points")
for x in np.linspace(.02, .98, 25)*l:
    e = 1/(2*c) if l/4 < x < 3*l/4 else 0
    assert abs(x/l-.25) < 1e-9 or abs(x/l-.75) < 1e-9 or abs(y(x, l/2/c)-e) < 1e-4
print("t=l/2c: 1/(2c) on (l/4,3l/4), else 0; at x=l/4: 4c*y =", round(4*c*y(l/4, l/2/c), 5))
# an independent finite-difference (leapfrog, CFL=1 is exact) run with a discrete delta velocity
M = 400; h = l/M; dt = h/c
v = np.zeros(M+1); v[M//4] = 1/h
y0 = np.zeros(M+1); y1 = dt*v
for j in range(1, M//2):
    y2 = np.zeros(M+1); y2[1:-1] = y1[2:]+y1[:-2]-y0[1:-1]; y0, y1 = y1, y2
av = (y1[1:]+y1[:-1])/2; X = (np.arange(M)+.5)/M
ins = (X > .26) & (X < .74); out = (X < .24) | (X > .76)
assert np.allclose(av[ins], 1/(2*c)) and np.allclose(av[out], 0)
print("leapfrog simulation (cell averages) agrees")
