import sympy as sp, mpmath as mp
x,y,a=sp.symbols('x y a',positive=True)
X=sp.symbols('X',real=True)
psi=(sp.atan((X+a)/y)-sp.atan((X-a)/y))/sp.pi
assert sp.simplify(sp.diff(psi,X,2)+sp.diff(psi,y,2))==0
print("closed form harmonic: OK")
# inverse transform of e^{-|k|y}
for xv,yv in ((0.3,0.7),(-2.1,1.3)):
    v=mp.quad(lambda k:mp.cos(k*xv)*mp.exp(-k*yv),[0,5,10,20,40,80])/mp.pi
    assert abs(v-yv/(mp.pi*(xv**2+yv**2)))<1e-10
print("kernel: OK")
A=1.4
cl=lambda xv,yv:(mp.atan((xv+A)/yv)-mp.atan((xv-A)/yv))/mp.pi
for xv in (-3,-1.4,-.2,0,.9,1.4,2.5):
    for yv in (.05,.5,2,9):
        pts=sorted({-A,A,min(max(xv,-A),A)})
        q=yv/mp.pi*mp.quad(lambda u:1/((xv-u)**2+yv**2),mp.linspace(-A,A,41))
        assert abs(q-cl(xv,yv))<1e-9
        # independent: Fourier inversion of f^ e^{-|k|y}, f^=2 sin(ka)/k
        if yv>=.5:
            r=mp.quad(lambda k:2*mp.sin(k*A)/k*mp.cos(k*xv)*mp.exp(-k*yv),mp.linspace(1e-15,60/yv,60))/mp.pi
            assert abs(r-cl(xv,yv))<1e-8
print("Poisson integral and Fourier integral agree with arctan form: OK")
for yv in (.01,.5,3): assert abs(cl(A,yv)-mp.atan(2*A/yv)/mp.pi)<1e-12 and abs(cl(-A,yv)-cl(A,yv))<1e-12
print("x=+-a: small y",cl(A,1e-6),"; y*psi at large y",1e6*cl(A,1e6),"expect",2*A/mp.pi)
assert abs(cl(A,1e-6)-.5)<1e-5 and abs(1e6*cl(A,1e6)-2*A/mp.pi)<1e-6
for yv in (.2,1,4):
    row=[cl(t*.1,yv) for t in range(0,60)]
    assert all(p>q for p,q in zip(row,row[1:]))
print("decreasing in |x|: OK\nALL OK")
