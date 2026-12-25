import sympy as sp, mpmath as mp
u,v=sp.symbols('u v',real=True); f=sp.Function('f')(u); g=sp.Function('g')(u)
s=sp.Matrix([f*sp.cos(v),f*sp.sin(v),g]); su,sv=s.diff(u),s.diff(v)
c=su.cross(sv); E,F,G=[sp.simplify(x) for x in(su.dot(su),su.dot(sv),sv.dot(sv))]
assert sp.simplify(E-f.diff(u)**2-g.diff(u)**2)==0 and F==0 and sp.simplify(G-f**2)==0
n=c/f  # unit normal when f>0 and arc length
assert sp.simplify(n.dot(n)-f.diff(u)**2-g.diff(u)**2)==0
L,M,N=[sp.simplify(x.dot(n)) for x in(su.diff(u),su.diff(v),sv.diff(v))]
print('L,M,N =',L,',',M,',',N)
# impose arc length through f=fn of angle: f'=cos t, g'=sin t
t=sp.Function('t')(u)
def arc(e):
    e=e.subs({f.diff(u,2):sp.cos(t).diff(u),g.diff(u,2):sp.sin(t).diff(u)})
    return e.subs({f.diff(u):sp.cos(t),g.diff(u):sp.sin(t)})
assert sp.simplify(arc((L*N-M**2)/(E*G-F**2)+f.diff(u,2)/f))==0; print('K=-f\'\'/f ok')
# (b) K computed from raw determinant formula on the torus, integrated numerically
ft,gt=sp.cos(u)+2,sp.sin(u)
KdA=sp.lambdify(u,sp.simplify((L*N/(E*G)*f).subs({f:ft,g:gt}).doit()),'mpmath')
I=2*mp.pi*mp.quad(KdA,[0,mp.pi,2*mp.pi]); print('torus integral',mp.nstr(I,5)); assert abs(I)<1e-12
print('outer half integral / pi =',mp.nstr(2*mp.quad(KdA,[-mp.pi/2,mp.pi/2]),8))
# (c) f=C sin u: tangent directions at the axis point are coplanar iff C=1; total curvature 4 pi C
C=sp.symbols('C',positive=True); h=sp.sqrt(1-C**2)
d=sp.Matrix([[C*sp.cos(a),C*sp.sin(a),h] for a in(0,2*sp.pi/3,4*sp.pi/3)]).det()
print('det of three tangents:',sp.factor(d)); assert sp.solve(d,C)==[1]
print('total curvature',sp.integrate(C*sp.sin(u),(u,0,sp.pi))*2*sp.pi,'(Gauss-Bonnet for a sphere: 4 pi => C=1)')
