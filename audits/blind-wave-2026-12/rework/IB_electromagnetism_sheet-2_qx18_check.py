# Tests the interior field, force and pressure directly (Biot-Savart quadrature + vector calculus).
import sympy as sp, numpy as np
x,y,z=sp.symbols('x y z',real=True); mu,J,a=sp.symbols('mu0 J a',positive=True)
s2=x**2+y**2
B=sp.Matrix([-y,x,0])*mu*J/2                      # (1/2) mu0 J s e_phi
curl=lambda F: sp.Matrix([F[2].diff(y)-F[1].diff(z),F[0].diff(z)-F[2].diff(x),F[1].diff(x)-F[0].diff(y)])
assert sp.simplify(curl(B)-mu*sp.Matrix([0,0,J]))==sp.zeros(3,1)
assert sum(B[i].diff(v) for i,v in enumerate((x,y,z)))==0
F=sp.Matrix([0,0,J]).cross(B)
assert sp.simplify(F+mu*J**2/2*sp.Matrix([x,y,0]))==sp.zeros(3,1)
p=mu*J**2/4*(a**2-s2)
assert sp.simplify(-sp.Matrix([p.diff(v) for v in (x,y,z)])+F)==sp.zeros(3,1)
assert sp.simplify(p.subs(x,sp.sqrt(a**2-y**2)))==0
# independent: sum over line currents (mu0=J=a=1), B = int (1/2pi) e_z x r/r^2; polar coords about field point
def Bnum(s,n=20000):
    t=(np.arange(n)+.5)*2*np.pi/n                 # chord length from field point (s,0) in direction t
    R=-s*np.cos(t)+np.sqrt(1-s*s*np.sin(t)**2)
    # source at field+R e(t): contribution e_z x (-e(t))/(2pi) dr dt
    return np.array([np.mean(R*np.sin(t)), np.mean(-R*np.cos(t))])
for s in (0,.3,.7,.95):
    b=Bnum(s); print(s,b,s/2); assert np.allclose(b,[0,s/2],atol=1e-6)
print("all checks passed")
