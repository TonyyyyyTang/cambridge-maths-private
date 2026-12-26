import sympy as sp, mpmath as mp
x,y,a=sp.symbols('x y a',positive=True); X=sp.Symbol('X',real=True)
u=X/(X**2+(2*a-y)**2)-X/(X**2+(2*a+y)**2); g=X/(X**2+a**2)-X/(X**2+9*a**2)
assert sp.simplify(sp.diff(u,X,2)+sp.diff(u,y,2))==0
assert sp.simplify(u.subs(y,0))==0 and sp.simplify(u.subs(y,a)-g)==0
# (a) with a test function
k=mp.mpf('1.3'); m=lambda t: mp.exp(-t*t)*(1+t); dm=lambda t: mp.exp(-t*t)*(1-2*t*(1+t))
FT=lambda f,k: mp.quad(lambda t:f(t)*mp.exp(-1j*k*t),[-9,-3,0,3,9])
assert abs(FT(dm,k)-1j*k*FT(m,k))<1e-10
# (b) complex alpha
for al in (mp.mpf(1),mp.mpc(1,2)):
    for xx in (-1.7,.4,3.):
        v=mp.quad(lambda k:-1j*mp.pi*mp.exp(-al*k)*(mp.exp(1j*k*xx)-mp.exp(-1j*k*xx)),mp.linspace(0,40,21))/(2*mp.pi)
        assert abs(v-xx/(xx**2+al**2))<1e-9
# (c) transform of g computed directly (sine integral), and inverse transform of g~ sinh ky/sinh ka
A=mp.mpf('0.8'); G=lambda t:t/(t*t+A*A)-t/(t*t+9*A*A)
for kk in (.7,2.):
    d=-2j*mp.quadosc(lambda t:G(t)*mp.sin(kk*t),[0,mp.inf],omega=kk)
    assert abs(d+1j*mp.pi*(mp.exp(-A*kk)-mp.exp(-3*A*kk)))<1e-8
for xx,yy in ((.5,.3),(-2.,.6),(1.1,.79)):
    v=mp.quad(lambda k:2*mp.pi*(mp.exp(-A*k)-mp.exp(-3*A*k))*mp.sinh(k*yy)/mp.sinh(k*A)*mp.sin(k*xx),mp.linspace(0,50,41))/(2*mp.pi)
    assert abs(v-(xx/(xx**2+(2*A-yy)**2)-xx/(xx**2+(2*A+yy)**2)))<1e-9
print("all checks passed")
