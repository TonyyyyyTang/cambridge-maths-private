import numpy as np, sympy as sp
# (a) pointwise identities used, with psi and its conjugate as independent functions
x=sp.symbols('x',real=True);h,m=sp.symbols('hbar m',positive=True)
f,g,V=[sp.Function(n)(x) for n in ('f','g','V')]   # f=psi, g=psi*
ft=sp.I*h/(2*m)*f.diff(x,2)-sp.I/h*V*f; gt=-sp.I*h/(2*m)*g.diff(x,2)+sp.I/h*V*g
J=g*f.diff(x)-g.diff(x)*f
assert sp.simplify(sp.expand(gt*f+g*ft-sp.I*h/(2*m)*J.diff(x)))==0
lhs=-sp.I*h*(gt*f.diff(x)+g*ft.diff(x))
B=-sp.I*h*g*ft-h**2/(2*m)*g.diff(x)*f.diff(x)+V*g*f
assert sp.simplify(sp.expand(lhs+V.diff(x)*g*f-B.diff(x)))==0
# (b) numerics: split-step evolution, anharmonic potential, hbar=0.7, m=1.3
hb,mm=0.7,1.3;N=2048;Lx=40.;X=(np.arange(N)-N//2)*Lx/N;dx=Lx/N;k=2*np.pi*np.fft.fftfreq(N,dx)
U=0.3*X**2+0.05*X**4+0.4*np.sin(X);dU=0.6*X+0.2*X**3+0.4*np.cos(X)
p=np.exp(-(X-1)**2/1.5+1j*X*(0.8+.2*X));p/=np.sqrt((abs(p)**2).sum()*dx)
dt=2e-4;ev=np.exp(-.5j*dt*U/hb);ek=np.exp(-.5j*dt*hb*k**2/mm);xs=[];ps=[];Fs=[]
for n in range(2001):
    d=abs(p)**2; xs.append((d*X).sum()*dx);Fs.append(-(d*dU).sum()*dx)
    ps.append((p.conj()*(hb/1j)*np.fft.ifft(1j*k*np.fft.fft(p))).sum().real*dx)
    p=ev*np.fft.ifft(ek*np.fft.fft(ev*p))
xs,ps,Fs=map(np.array,(xs,ps,Fs))
e1=abs((xs[2:]-xs[:-2])/(2*dt)-ps[1:-1]/mm).max();e2=abs((ps[2:]-ps[:-2])/(2*dt)-Fs[1:-1]).max()
print("max |d<x>/dt-<p>/m|",e1,"max |d<p>/dt+<V'>|",e2,"range of <p>",ps.min(),ps.max())
assert e1<1e-5 and e2<1e-5
