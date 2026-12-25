import sympy as sp, random
x,y=sp.symbols('x y',real=True)
def forms(s):
    sx,sy=s.diff(x),s.diff(y); w=sx.cross(sy)
    E,F,G=sx.dot(sx),sx.dot(sy),sy.dot(sy); W2=sp.expand(w.dot(w))
    # det II * W2 (unit normal w/|w|)
    d=(s.diff(x,2).dot(w))*(s.diff(y,2).dot(w))-(s.diff(x,y).dot(w))**2
    return E,F,G,W2,d
def brioschi(E,F,G):   # intrinsic route, uses only E,F,G
    h=sp.Rational(1,2)
    A=sp.Matrix([[-h*E.diff(y,2)+F.diff(x,y)-h*G.diff(x,2),h*E.diff(x),F.diff(x)-h*E.diff(y)],
                 [F.diff(y)-h*G.diff(x),E,F],[h*G.diff(y),F,G]])
    B=sp.Matrix([[0,h*E.diff(y),h*G.diff(x)],[h*E.diff(y),E,F],[h*G.diff(x),F,G]])
    return (A.det()-B.det())/(E*G-F**2)**2
E,F,G,W2,d=forms(sp.Matrix([x,y,x*y]))
K=-1/(1+x**2+y**2)**2
assert sp.simplify(d/W2**2-K)==0 and sp.simplify(brioschi(E,F,G)-K)==0
print('hyperboloid K = -1/(1+x^2+y^2)^2: extrinsic and Brioschi agree')
random.seed(1)
rp=lambda:sum(random.randint(-3,3)*x**k for k in range(4))
for t in range(5):
    a=sp.Matrix([rp() for _ in range(3)]); b=sp.Matrix([rp() for _ in range(3)])
    ap,bp=a.diff(x),b.diff(x)
    E=ap.dot(ap)+2*y*ap.dot(bp)+y**2*bp.dot(bp); F=ap.dot(b)+y*b.dot(bp); G=b.dot(b)
    e=forms(a+y*b); assert all(sp.expand(p-q)==0 for p,q in zip(e[:3],(E,F,G)))
    T=ap.dot(b.cross(bp)); Kf=-T**2/(E*G-F**2)**2
    pt={x:sp.Rational(2,7),y:sp.Rational(-3,5)}
    assert sp.simplify(brioschi(E,F,G).subs(pt)-Kf.subs(pt))==0
    assert Kf.subs(pt)!=0
print('ruled surfaces: E,F,G and K=-T^2/(EG-F^2)^2 agree with Brioschi, 5 random cases')
# developable: tangent surface of twisted cubic has T=0 and K=0
a=sp.Matrix([x,x**2,x**3]); b=a.diff(x); E,F,G,W2,d=forms(a+y*b)
assert sp.expand(a.diff(x).dot(b.cross(b.diff(x))))==0 and sp.simplify(brioschi(E,F,G))==0
print('tangent developable: T=0, K=0')
