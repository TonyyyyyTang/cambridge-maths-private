import sympy as sp
# 1. momentum integral on an off-centre sphere for an exact rotational steady Euler flow
x,y,z = X = sp.symbols('x y z', real=True); rho = sp.Rational(3,2)
u = (x+3*y, x-y, sp.Integer(0))            # divergence-free, rotational, (u.grad)u is a gradient
assert sum(sp.diff(u[i],X[i]) for i in range(3)) == 0
conv = [sp.expand(sum(u[j]*sp.diff(u[i],X[j]) for j in range(3))) for i in range(3)]
phi = sum(sp.integrate(c, v) for c, v in zip(conv, X)); p = -rho*phi
assert all(sp.simplify(rho*conv[i]+sp.diff(p,X[i])) == 0 for i in range(3)), conv
print('test flow u =',u,' vorticity_z =',sp.diff(u[1],x)-sp.diff(u[0],y))
th,ph = sp.symbols('theta phi', real=True)
n = (sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph), sp.cos(th)); a = 2
pt = {x:sp.Rational(1,3)+a*n[0], y:-sp.Rational(1,2)+a*n[1], z:1+a*n[2]}
for i in range(3):
    e = (p*n[i]+rho*sum(n[j]*u[j] for j in range(3))*u[i]).subs(pt)*a**2*sp.sin(th)
    v = sp.integrate(sp.integrate(sp.expand(e),(ph,0,2*sp.pi)),(th,0,sp.pi))
    assert sp.simplify(v) == 0
print('momentum integral vanishes on sphere: OK')
# 2. area and momentum flux of the sheet cross-section, parametrised directly
r,d,al,U,s,rh,A = sp.symbols('r d alpha u s rho A', positive=True)
rad = r*sp.sin(al)+s*sp.cos(al)           # s = normal offset from mid-surface
area = sp.simplify(sp.integrate(2*sp.pi*rad,(s,-d/2,d/2)))
dsol = sp.solve(sp.Eq(area*U, A*U), d)[0]
print('d =', dsol); assert sp.simplify(dsol-A/(2*sp.pi*r*sp.sin(al))) == 0
v = sp.Matrix([sp.cos(al), sp.sin(al)*sp.cos(ph), sp.sin(al)*sp.sin(ph)])*U
out = v.applyfunc(lambda c: sp.simplify(sp.integrate(sp.integrate(rh*U*c*rad,(s,-d/2,d/2)),(ph,0,2*sp.pi)).subs(d,dsol)))
F = sp.simplify(rh*A*U**2*sp.Matrix([1,0,0]) - out)
print('F =', list(F)); assert sp.simplify(F[0]-rh*A*U**2*(1-sp.cos(al))) == 0 and F[1] == 0 and F[2] == 0
print('PASS')
