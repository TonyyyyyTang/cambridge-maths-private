import sympy as sp, numpy as np
x,y=sp.symbols('x y',real=True); a,p,lam,e0=sp.symbols('a p lambda epsilon0',positive=True)
# superpose the single-wire fields and compare with -grad phi
def E1(X): 
    r2=(x-X)**2+y**2; return sp.Matrix([(x-X)/r2,y/r2])*lam/(2*sp.pi*e0)
E=E1(a)-E1(-a)
phi=lam/(4*sp.pi*e0)*sp.log(((x+a)**2+y**2)/((x-a)**2+y**2))
assert sp.simplify(E+sp.Matrix([phi.diff(x),phi.diff(y)]))==sp.zeros(2,1)
# potential on the claimed circles
kk=sp.lambdify((x,y,a),2*sp.pi*e0*phi/lam)
for A in (.7,2.):
  for k in (-2.,-.3,.1,1.5):
    for th in np.linspace(.1,6.2,9):
      X=A/np.tanh(k)+A/abs(np.sinh(k))*np.cos(th); Y=A/abs(np.sinh(k))*np.sin(th)
      assert abs(kk(X,Y,A)-k)<1e-9
assert sp.simplify(phi.subs(x,0))==0
assert sp.simplify(E.subs(x,0)-sp.Matrix([-lam*a/(sp.pi*e0*(a**2+y**2)),0]))==sp.zeros(2,1)
# field lines: E tangent to circle x^2+(y-c)^2=a^2+c^2 through the wires
c=(x**2+y**2-a**2)/(2*y)
assert sp.simplify(E[0]*x+E[1]*(y-c))==0
# dipole limit
lim=E.subs(lam,p/a).applyfunc(lambda f: sp.simplify(sp.limit(sp.together(f),a,0)))
r2=x**2+y**2
assert sp.simplify(lim-p/(sp.pi*e0*r2**2)*sp.Matrix([x**2-y**2,2*x*y]))==sp.zeros(2,1)
print("limit field",lim.T); print("PASS")
