import sympy as sp
u,v,t,z,th=sp.symbols('u v t z theta',real=True)
f,g=sp.Function('f')(u),sp.Function('g')(u)
s=sp.Matrix([f*sp.cos(v),f*sp.sin(v),g]); c=s.diff(u).cross(s.diff(v))
assert sp.simplify(c.dot(c)-f**2*(f.diff(u)**2+g.diff(u)**2))==0
# Rotated line (p+zq,z): r^2 is d^2+m^2(z-z0)^2 with d^2=det(p,q)^2/|q|^2
p1,p2,q1,q2=sp.symbols('p1 p2 q1 q2',real=True)
m2=q1**2+q2**2; z0=-(p1*q1+p2*q2)/m2; d2=(p1*q2-p2*q1)**2/m2
r2=(p1+z*q1)**2+(p2+z*q2)**2
assert sp.simplify(r2-d2-m2*(z-z0)**2)==0
# affine map carries H to x^2+y^2=1+z^2 : (r2/d2)-1-(m(z-z0)/d)^2=0
assert sp.simplify(r2/d2-1-m2*(z-z0)**2/d2)==0
# rulings of the standard hyperboloid: regular, b'!=0, on surface
S=sp.symbols('s',real=True)
a=sp.Matrix([sp.cos(S),sp.sin(S),0]); b=sp.Matrix([-sp.sin(S),sp.cos(S),1])/sp.sqrt(2)
P=a+t*b; assert sp.simplify(P[0]**2+P[1]**2-1-P[2]**2)==0
n=(a.diff(S)+t*b.diff(S)).cross(b); print('hyperboloid |normal|^2 =',sp.simplify(n.dot(n)))
# planar case: tangent lines b=(cos,sin,0) always give a zero of the normal
al,be=sp.symbols('alpha beta',real=True)   # a'=(al,be,0)
b=sp.Matrix([sp.cos(S),sp.sin(S),0]); n=(sp.Matrix([al,be,0])+t*b.diff(S)).cross(b)
n=sp.simplify(n); T=al*sp.sin(S)-be*sp.cos(S)
print('planar normal =',n.T,'; zero at t =',T)
assert sp.simplify(n.subs(t,T))==sp.zeros(3,1)
print('all checks passed')
