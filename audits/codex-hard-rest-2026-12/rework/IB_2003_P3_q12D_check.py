"""Finite-difference solve of the PDE with a narrow unit-mass Gaussian blow, l != 1,
compared with the series (each coefficient times the Gaussian's Fourier factor)."""
import numpy as np
def series(x,t,l,c,k,a,s,N=400,pref=None):
    pref=2/l if pref is None else pref
    y=np.zeros_like(x)
    for n in range(1,N+1):
        al=np.pi*c*n/l; w=np.sqrt(complex(al**2-k**2))
        T=t if abs(w)<1e-9 else (np.sin(w*t)/w).real
        y+=pref*np.exp(-k*t)*T*np.sin(al*a/c)*np.sin(al*x/c)*np.exp(-(n*np.pi*s/l)**2/2)
    return y
def fd(l,c,k,a,s,tend,M=4000):
    x=np.linspace(0,l,M+1); h=x[1]; dt=.8*h/c; n=int(round(tend/dt)); dt=tend/n; r=(c*dt/h)**2
    g=np.exp(-(x-a)**2/2/s**2)/np.sqrt(2*np.pi)/s
    lap=lambda y: np.concatenate([[0],y[2:]-2*y[1:-1]+y[:-2],[0]])
    y0=np.zeros(M+1); y1=dt*g*(1-k*dt)+dt**3/6*(4*k*k*g+c*c*lap(g)/h**2)
    y1[0]=y1[-1]=0
    for _ in range(n-1):
        y0,y1=y1,(2*y1-(1-k*dt)*y0+r*lap(y1))/(1+k*dt)
    return x,y1
l,c,a,s=2.,1.3,.7,.04; kc=np.pi*c/l
for k in (.3,kc,2.7*kc):
    for t in (.6,2.9):
        x,y=fd(l,c,k,a,s,t); Y=series(x,t,l,c,k,a,s)
        rel=np.abs(y-Y).max()/np.abs(Y).max()
        printed=np.abs(y-series(x,t,l,c,k,a,s,pref=2.)).max()/np.abs(Y).max()
        print(f"k/k_c={k/kc:.2f} t={t}: rel err with 2/l {rel:.1e}; with printed 2 {printed:.2f}")
        assert rel<2e-3 and printed>.5
# large damping: (1/2k) * heat kernel with D=c^2/2k
k=60*kc; t=.5*2*k/(np.pi*c/l)**2; x=np.linspace(0,l,401)
D=c*c/2/k; H=sum(2/l*np.exp(-D*(n*np.pi/l)**2*t)*np.sin(n*np.pi*a/l)*np.sin(n*np.pi*x/l) for n in range(1,100))/2/k
def Tover(n):
    al=np.pi*c*n/l; O=np.sqrt(k*k-al*al); return np.exp(-al*al/(k+O)*t)*(1-np.exp(-2*O*t))/2/O
Y=sum(2/l*Tover(n)*np.sin(n*np.pi*a/l)*np.sin(n*np.pi*x/l) for n in range(1,50))
e=np.abs(Y-H).max()/np.abs(Y).max(); print("large-damping diffusion limit rel err",f"{e:.1e}"); assert e<2e-3
# small damping, k->0, c t less than distance to walls: box of height 1/(2c)
x=np.array([a,a+.3,a+.6]); Y=series(x,.35,l,c,1e-6,a,1e-3,N=6000); print("k->0 profile",Y,"1/(2c)=",1/2/c)
assert np.allclose(Y,[1/2/c,1/2/c,0],atol=2e-3)
# decay rate maximal at k_c
rate=lambda k:k-np.sqrt(max(k*k-kc*kc,0)); ks=np.linspace(.01,5*kc,2001); assert abs(ks[np.argmax([rate(z) for z in ks])]-kc)<.01
print("late-time decay rate of mode 1 is largest at k_c")
