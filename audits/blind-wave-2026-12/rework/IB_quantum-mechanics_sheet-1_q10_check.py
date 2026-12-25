import sympy as sp, numpy as np
x=sp.symbols('x',real=True);t=sp.symbols('t',real=True);h,m,a=sp.symbols('hbar m alpha',positive=True)
G=sp.Function('gamma')(t)
p=G**sp.Rational(-1,2)*sp.exp(-x**2/(2*G))
res=sp.simplify((sp.I*h*sp.diff(p,t)+h**2/(2*m)*sp.diff(p,x,2))/p)
target=(sp.I*h*sp.diff(G,t)+h**2/m)*(x**2-G)/(2*G**2)
assert sp.simplify(res-target)==0
g=a+sp.I*h*t/m
assert sp.simplify(sp.I*h*sp.diff(g,t)+h**2/m)==0
# numeric: direct |psi|^2 v. formula, norm, variance, and free propagation by FFT from t=0
H,Mm,al=1.3,0.8,0.6
X=np.linspace(-80,80,2**14,endpoint=False);dx=X[1]-X[0];k=2*np.pi*np.fft.fftfreq(X.size,dx)
C=(al/np.pi)**.25
psi=lambda T:C*(al+1j*H*T/Mm)**-.5*np.exp(-X**2/2/(al+1j*H*T/Mm))
for T in (0,.7,3.):
    prop=np.fft.ifft(np.fft.fft(psi(0))*np.exp(-1j*H*k**2*T/2/Mm))
    D=al**2+(H*T/Mm)**2
    rho=np.sqrt(al/np.pi/D)*np.exp(-al*X**2/D)
    e=[abs(prop-psi(T)).max(),abs(abs(psi(T))**2-rho).max(),abs(rho.sum()*dx-1),abs((X**2*rho).sum()*dx-D/2/al)]
    print(T,e); assert max(e)<1e-9
print("PASS")
