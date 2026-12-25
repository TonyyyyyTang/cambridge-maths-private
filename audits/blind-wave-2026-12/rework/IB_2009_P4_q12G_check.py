import sympy as sp
x,y = sp.symbols('x y', real=True); f = sp.Function('f')(x,y)
def K(r,a,b):
    ra,rb = r.diff(a), r.diff(b); m = ra.cross(rb); W2 = m.dot(m)
    # K = (det(raa,ra,rb)det(rbb,ra,rb)-det(rab,ra,rb)^2)/W^4
    return sp.simplify((r.diff(a,2).dot(m)*r.diff(b,2).dot(m)-r.diff(a,b).dot(m)**2)/W2**2)
# intrinsic check (Brioschi) of the graph formula, independent of the second fundamental form
def brioschi(E,F,G,u,v):
    M1 = sp.Matrix([[-E.diff(v,2)/2+F.diff(u,v)-G.diff(u,2)/2, E.diff(u)/2, F.diff(u)-E.diff(v)/2],
                    [F.diff(v)-G.diff(u)/2, E, F],[G.diff(v)/2, F, G]])
    M2 = sp.Matrix([[0,E.diff(v)/2,G.diff(u)/2],[E.diff(v)/2,E,F],[G.diff(u)/2,F,G]])
    return (M1.det()-M2.det())/(E*G-F**2)**2
fx,fy = f.diff(x), f.diff(y)
claim = (f.diff(x,2)*f.diff(y,2)-f.diff(x,y)**2)/(1+fx**2+fy**2)**2
assert sp.simplify(K(sp.Matrix([x,y,f]),x,y)-claim) == 0
assert sp.simplify(brioschi(1+fx**2, fx*fy, 1+fy**2, x, y)-claim) == 0
print('graph formula OK (extrinsic and Brioschi)')
s = sp.sqrt(4-x**2-y**2); print('sphere radius 2: K =', sp.simplify(claim.subs(f,s).doit()))
assert sp.simplify(claim.subs(f,s).doit()-sp.Rational(1,4)) == 0
th,ph = sp.symbols('theta phi', real=True); R,a = 2,1
r = sp.Matrix([(R+a*sp.cos(th))*sp.cos(ph),(R+a*sp.cos(th))*sp.sin(ph),a*sp.sin(th)])
Kt = K(r,th,ph); print('torus K =', Kt)
assert sp.simplify(Kt-sp.cos(th)/(a*(R+a*sp.cos(th)))) == 0
print('outer/inner:', Kt.subs(th,0), Kt.subs(th,sp.pi), ' total curvature:', sp.integrate(Kt*a*(R+a*sp.cos(th)),(th,0,2*sp.pi))*2*sp.pi)
print('PASS')
