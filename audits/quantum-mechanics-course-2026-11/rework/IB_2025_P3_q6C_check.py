import sympy as sp, numpy as np
x=sp.symbols('x',real=True); hb,m,k=sp.symbols('hbar m k',positive=True)
f=sp.Function('f')(x)
P=lambda u:-sp.I*hb*sp.diff(u,x); H=lambda u:-hb**2/(2*m)*sp.diff(u,x,2)+k*x**2/2*u
assert sp.simplify(sp.I/hb*(H(P(f))-P(H(f)))+k*x*f)==0
assert sp.simplify(sp.I/hb*(H(x*f)-x*H(f))-P(f)/m)==0
# split-step evolution of a non-Gaussian state, hbar=1
n,Lx=1024,40.; s=(np.arange(n)-n/2)*Lx/n; dx=Lx/n; kk=2*np.pi*np.fft.fftfreq(n,dx)
M,K,dt=1.3,0.7,1e-3
u=(1+.5*s+.3j*s**2)*np.exp(-(s-1)**2/2+.8j*s); u=u/np.sqrt(np.sum(abs(u)**2)*dx)
Qs,Ps=[],[]
for _ in range(3001):
    Qs.append(np.sum(s*abs(u)**2)*dx)
    Ps.append((np.sum(u.conj()*np.fft.ifft(kk*np.fft.fft(u)))*dx).real)
    u=u*np.exp(-1j*K*s**2/2*dt/2); u=np.fft.ifft(np.exp(-1j*kk**2/(2*M)*dt)*np.fft.fft(u)); u=u*np.exp(-1j*K*s**2/2*dt/2)
Qs,Ps=np.array(Qs),np.array(Ps)
assert np.max(abs(Ps))>.5
assert np.max(abs(np.gradient(Ps,dt)[1:-1]+K*Qs[1:-1]))<1e-4
assert np.max(abs(M*np.gradient(Qs,dt)[1:-1]-Ps[1:-1]))<1e-4
w=np.sqrt(K/M); t=np.arange(3001)*dt
assert np.max(abs(Qs-(Qs[0]*np.cos(w*t)+Ps[0]/(M*w)*np.sin(w*t))))<1e-4
print("PASS IB/2025/P3/q6C: d<P>/dt=-k<Q>, m d<Q>/dt=<P> (symbolic and by time evolution)")
