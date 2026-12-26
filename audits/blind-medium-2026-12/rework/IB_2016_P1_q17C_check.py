import sympy as sp
x,y,z,t,Om,a=sp.symbols('x y z t Omega a',real=True); X=sp.Matrix([x,y,z])
f=[sp.Function(n)(x,y,z) for n in 'uvw']; u=sp.Matrix(f); P=sp.Function('P')(x,y,z)  # P=p/rho+chi
grad=lambda s: sp.Matrix([sp.diff(s,c) for c in X])
curl=lambda F: sp.Matrix([F[2].diff(y)-F[1].diff(z),F[0].diff(z)-F[2].diff(x),F[1].diff(x)-F[0].diff(y)])
adv=lambda F: sp.Matrix([sum(F[j]*F[i].diff(X[j]) for j in range(3)) for i in range(3)])
S=lambda M: sp.simplify(M)
assert S(adv(u)-grad(u.dot(u)/2)+u.cross(curl(u)))==sp.zeros(3,1); print("(a) identity for generic u: ok")
W=sp.Matrix([0,0,Om]); r2=x**2+y**2
assert S(-W.cross(W.cross(X))-grad(Om**2*r2/2))==sp.zeros(3,1); print("centrifugal force = grad(Om^2 r^2/2): ok")
res=adv(u)+2*W.cross(u)+W.cross(W.cross(X))+grad(P)     # steady rotating-frame residual
H=u.dot(u)/2+P-Om**2*r2/2
assert S(u.dot(res)-u.dot(grad(H)))==0; print("(iii) u.residual = u.grad H (generic): ok; Om=0 gives (ii)")
# exact solution: inertial solid-body rotation a+Om seen from the rotating frame
U=sp.Matrix([-a*y,a*x,0]); PP=(a+Om)**2*r2/2
assert S(adv(U)+2*W.cross(U)+W.cross(W.cross(X))+grad(PP))==sp.zeros(3,1)
HH=sp.factor(U.dot(U)/2+PP-Om**2*r2/2); assert S(U.dot(grad(HH)))==0
print("example H =",HH,"(constant on circles, not globally)")
wrong=U.dot(U)/2+PP+Om**2*r2/2; print("Om=0:",sp.factor(HH.subs(Om,0)))
# unsteady irrotational example phi = g(t)(x^2-y^2)/2, P from Bernoulli, verify Euler
g=sp.Function('g')(t); phi=g*(x**2-y**2)/2; v=grad(phi); Pb=-phi.diff(t)-v.dot(v)/2
assert S(v.diff(t)+adv(v)+grad(Pb))==sp.zeros(3,1); print("(i) unsteady potential flow satisfies Euler with Bernoulli pressure: ok")
