import numpy as np, sympy as sp
x = sp.symbols('x', real=True)
fs = sp.exp(-(x-sp.Rational(3,10))**2)*(1+x)
F = [sp.lambdify(x, sp.diff(fs, x, k), 'numpy') for k in range(4)]
X = np.linspace(-12, 12, 4_800_001); h = X[1]-X[0]; I = lambda v: v.sum()*h
f = F[0](X); f0 = [float(g(0.0)) for g in F]
eps = .01; d = np.exp(-X**2/eps**2)/(eps*np.sqrt(np.pi))        # nascent delta
for a in (2., -3.): 
    v = I(f*np.exp(-(a*X)**2/eps**2)/(eps*np.sqrt(np.pi))); print("(a)", a, v, f0[0]/abs(a)); assert abs(v-f0[0]/abs(a)) < 1e-3
d1 = -2*X/eps**2*d; d2 = (4*X**2/eps**4-2/eps**2)*d; d3 = (-8*X**3/eps**6+12*X/eps**4)*d
print("(b)", I(f*X*d1), -f0[0]); assert abs(I(f*X*d1)+f0[0]) < 1e-3
for m, dm in ((1,d1),(2,d2),(3,d3)):
    v = I(f*dm); print("(c)", m, v, (-1)**m*f0[m]); assert abs(v-(-1)**m*f0[m]) < 1e-2
for n in (10, 100, 1000): v = I(f*n/np.pi/((n*X)**2+1)); print("(d)", n, v, f0[0])
assert abs(v-f0[0]) < 3e-3
for n in (10, 100): v = I(f*n**3*X*np.exp(-(n*X)**2)); print("(e)(i)", n, v, np.sqrt(np.pi)/2*f0[1])
assert abs(v-np.sqrt(np.pi)/2*f0[1]) < 1e-3
for n in (2, 5, 20): v = I(f*n/np.pi*np.sinc(n*X/np.pi)); print("(e)(ii),(f)", n, v, f0[0])
assert abs(v-f0[0]) < 1e-6
