import sympy as sp, cmath, math
x,y=sp.symbols('x y',real=True)
phi=sp.atan(y/x); psi=-sp.log(x**2+y**2)/2
s=sp.simplify
assert s(phi.diff(x,2)+phi.diff(y,2))==0 and s(psi.diff(x,2)+psi.diff(y,2))==0
assert s(phi.diff(x)-psi.diff(y))==0 and s(phi.diff(y)+psi.diff(x))==0
assert s(phi.diff(x)*psi.diff(x)+phi.diff(y)*psi.diff(y))==0
for z in (1+2j,.3-1j,-1+2j,-2-.7j):
    f=-1j*(cmath.log(z) if z.real>0 else cmath.log(-z))
    assert abs(f.real-math.atan(z.imag/z.real))<1e-12 and abs(f.imag+math.log(abs(z)))<1e-12
print('harmonic, Cauchy-Riemann, orthogonality, and f=-i log(+-z) on x>0 / x<0 verified')
