import sympy as sp, numpy as np
x,hb,m=sp.symbols('x hbar m',positive=True); X=sp.symbols('X',real=True)
f=sp.Function('f')(X); g=sp.Function('g')(X); V=sp.Function('V')(X)
H=lambda u:-hb**2/(2*m)*u.diff(X,2)+V*u; p=lambda u:-sp.I*hb*u.diff(X)
assert sp.simplify(H(X*f)-X*H(f)+sp.I*hb/m*p(f))==0
assert sp.simplify(H(p(f))-p(H(f))-sp.I*hb*V.diff(X)*f)==0
print("[H,x]=-i hbar p/m, [H,p]=i hbar V'")
# g plays the part of phi* : g Hf - (Hg) f is a total derivative
assert sp.simplify(g*H(f)-H(g)*f+hb**2/(2*m)*(g*f.diff(X)-g.diff(X)*f).diff(X))==0
print("Green identity for H verified")
# independent test: split-step evolution in an anharmonic potential, hbar=0.8, m=1.3
h,M=0.8,1.3; N=1024; L=24.; s=(np.arange(N)-N//2)*L/N; k=2*np.pi*np.fft.fftfreq(N,L/N); dx=L/N
W=0.5*s**2+0.3*s**3/(1+.05*s**2)+0.1*s**4; dW=np.gradient(W,dx,edge_order=2)
sx=sp.lambdify(X,sp.diff(X**2/2+sp.Rational(3,10)*X**3/(1+X**2/20)+X**4/10,X)); dW=sx(s)
psi=np.exp(-(s-1)**2/1.4+0.9j*s)*(1+0.4*s); psi/=np.sqrt((abs(psi)**2).sum()*dx)
dt=2e-4; eV=np.exp(-.5j*W*dt/h); eK=np.exp(-1j*h*k**2*dt/(2*M)); rec=[]
for n in range(5001):
    if n%1000 in(0,1,999) :
        P=np.fft.ifft(h*k*np.fft.fft(psi)); q=abs(psi)**2
        rec.append((n,(s*q).sum()*dx,(psi.conj()*P).sum().real*dx,(-dW*q).sum()*dx))
    psi=eV*np.fft.ifft(eK*np.fft.fft(eV*psi))
D={r[0]:r[1:] for r in rec}
for n in(1000,2000,3000,4000):
    a,b,c=D[n-1],D[n],D[n+1]; dX=(c[0]-a[0])/(2*dt); dP=(c[1]-a[1])/(2*dt)
    print(f"t={n*dt:.1f}: d<x>/dt={dX:.6f} <p>/m={b[1]/M:.6f} | d<p>/dt={dP:.6f} <-V'>={b[2]:.6f}")
    assert abs(dX-b[1]/M)<1e-5 and abs(dP-b[2])<1e-5
