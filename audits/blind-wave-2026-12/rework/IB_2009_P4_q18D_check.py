import sympy as sp
x,y,z,t=sp.symbols('x y z t',real=True); a,b,h,g,W,ep=sp.symbols('a b h g Omega epsilon',positive=True)
for m,n in ((1,0),(0,2),(2,3)):
    k=sp.pi*sp.sqrt(sp.Integer(m)**2/a**2+sp.Integer(n)**2/b**2); w2=g*k*sp.tanh(k*h); w=sp.sqrt(w2)
    X=sp.cos(m*sp.pi*x/a)*sp.cos(n*sp.pi*y/b); cz=sp.cosh(k*(z+h))/(k*sp.sinh(k*h))
    vals={a:1.3,b:.8,h:.6,g:9.8,W:2.9,ep:.01,x:.37,y:.21,t:.77}
    N=lambda e:abs(complex(sp.N(e.subs(vals),30)))
    def test(A,force):
        eta=A*X; phi=sp.diff(A,t)*cz*X
        r=[(sp.diff(phi,x,2)+sp.diff(phi,y,2)+sp.diff(phi,z,2)).subs(z,-.2),
           sp.diff(phi,x).subs(x,0),sp.diff(phi,x).subs(x,a),sp.diff(phi,y).subs(y,0),sp.diff(phi,y).subs(y,b),
           sp.diff(phi,z).subs(z,-h),sp.diff(eta,t)-sp.diff(phi,z).subs(z,0),
           sp.diff(phi,t).subs(z,0)+g*eta+force]
        assert max(N(e) for e in r)<1e-10,[N(e) for e in r]
    p=lambda O:ep*g*h*sp.sin(O*t)*X
    test(sp.cos(w*t),0)
    test(ep*h*w2/(W**2-w2)*sp.sin(W*t),p(W))
    test(ep*h*w2/(W**2-w2)*(sp.sin(W*t)-W/w*sp.sin(w*t)),p(W))
    Ar=ep*h/2*(w*t*sp.cos(w*t)-sp.sin(w*t)); test(Ar,p(w))
    assert N(Ar.subs(t,0))<1e-12 and N(sp.diff(Ar,t).subs(t,0))<1e-12
    # resonance is the limit of the rest-start solution
    A0=ep*h*w2/(W**2-w2)*(sp.sin(W*t)-W/w*sp.sin(w*t))
    assert N(A0.subs(W,w*(1+sp.Float('1e-9',40)))-Ar)<1e-7
    print("mode",(m,n),"free, forced, rest-start and resonant solutions satisfy every equation")
print("ALL PASS")
