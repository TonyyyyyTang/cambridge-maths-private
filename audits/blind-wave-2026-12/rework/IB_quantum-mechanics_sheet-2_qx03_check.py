import numpy as np, sympy as sp
rng=np.random.default_rng(1); worst=0; bad=np.inf
for n in range(1,8):
    for _ in range(50):
        H=lambda:(lambda M:M+M.conj().T)(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))
        A,B=H(),H(); v=rng.normal(size=n)+1j*rng.normal(size=n); C=A@B-B@A
        worst=max(worst,abs((1j*C)-(1j*C).conj().T).max(),abs(np.vdot(v,A@v).imag)/np.vdot(v,v).real)
        if n>1: bad=min(bad,abs(C-C.conj().T).max())
print("max violation",worst); assert worst<1e-10
print("without the factor i, min violation (must be >0)",bad); assert bad>1e-3
# differential operators: <f, i[x,p] g> = <i[x,p] f, g> with i[x,p] = -hbar; also A1=x^2, A2=p
x=sp.symbols('x',real=True); h=sp.symbols('hbar',positive=True)
f=(1+sp.I*x)*sp.exp(-x**2/2); g=(x+2*sp.I+x**2)*sp.exp(-x**2/2)
p=lambda u:-sp.I*h*sp.diff(u,x)
for a in (x,x**2):
    K=lambda u:sp.expand(sp.I*(a*p(u)-p(a*u)))
    l=sp.integrate(sp.expand(sp.conjugate(f)*K(g)),(x,-sp.oo,sp.oo)); r=sp.integrate(sp.expand(sp.conjugate(K(f))*g),(x,-sp.oo,sp.oo))
    assert sp.simplify(l-r)==0; print("i[",a,",p] symmetric, inner product",sp.simplify(l))
