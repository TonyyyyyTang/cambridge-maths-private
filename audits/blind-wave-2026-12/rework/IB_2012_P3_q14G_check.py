from sympy import *
t,x,y = symbols('t x y', real=True)
# (i) gamma''.sigma_u = d/dt(Eu'+Fv') - (E_u u'^2+2F_u u'v'+G_u v'^2)/2, same for v: generic graph-free test
U,Vv = symbols('U V'); u,v = Function('u')(t),Function('v')(t)
def verify(sig):
    E = sig.diff(U).dot(sig.diff(U)); F = sig.diff(U).dot(sig.diff(Vv)); G = sig.diff(Vv).dot(sig.diff(Vv))
    on = lambda e: e.subs({U:u,Vv:v})
    g2 = on(sig).diff(t,2); up,vp = u.diff(t),v.diff(t)
    e1 = (on(E)*up+on(F)*vp).diff(t)-(on(E.diff(U))*up**2+2*on(F.diff(U))*up*vp+on(G.diff(U))*vp**2)/2
    e2 = (on(F)*up+on(G)*vp).diff(t)-(on(E.diff(Vv))*up**2+2*on(F.diff(Vv))*up*vp+on(G.diff(Vv))*vp**2)/2
    return simplify(expand(g2.dot(on(sig.diff(U)))-e1)),simplify(expand(g2.dot(on(sig.diff(Vv)))-e2))
print("identity residuals:", verify(Matrix([U+Vv**2, U*Vv, U**3-Vv])), verify(Matrix([(2+cos(U))*cos(Vv),(2+cos(U))*sin(Vv),sin(U)])))
# (ii) z=f(x,y), plane x=0, curve (0,y(t),h(y)) unit speed: tangential part of gamma''
def tang(f):
    n = Matrix([-f.diff(x),-f.diff(y),1]).subs(x,0)
    h = f.subs(x,0); sp = sqrt(1+h.diff(y)**2)
    T = Matrix([0,1,h.diff(y)])/sp; acc = T.diff(y)/sp
    return simplify(acc.cross(n))
sym = sin(y)+x**2*(1+y**3)+x**4*cos(y); asym = sym+x*y
print("symmetric surface, gamma'' x n =", list(tang(sym)))
print("asymmetric surface vanishes?", tang(asym)==zeros(3,1))
assert tang(sym)==zeros(3,1) and tang(asym)!=zeros(3,1)
assert verify(Matrix([U+Vv**2, U*Vv, U**3-Vv]))==(0,0)
print("PASS")
