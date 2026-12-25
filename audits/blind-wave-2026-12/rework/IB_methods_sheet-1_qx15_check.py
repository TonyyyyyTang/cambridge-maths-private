# Compare the series with (a) d'Alembert images and (b) an independent leapfrog simulation.
import numpy as np
l,c,lam,B=1.3,0.7,0.9,0.4
def series(x,t,N=40000):
    n=2*np.arange(N)+1; s=(-1.0)**np.arange(N)
    return B*np.sin(np.pi*x/l)*np.sin(np.pi*c*t/l)+2*lam/(np.pi*c)*np.sum(s/n*np.sin(n*np.pi*x/l)*np.sin(n*np.pi*c*t/l))
def images(x,t):
    v=0
    for k in range(-20,21):          # odd, 2l-periodic extension of the delta
        v+=(abs(x-(l/2+2*k*l))<c*t)*1.0-(abs(x-(-l/2+2*k*l))<c*t)*1.0
    return B*np.sin(np.pi*x/l)*np.sin(np.pi*c*t/l)+lam/(2*c)*v
rng=np.random.default_rng(1); m=0;k=0
while k<200:
    x=rng.uniform(0,l);t=rng.uniform(0,8)
    d=[abs(abs(x-(s*l/2+2*j*l))-c*t) for j in range(-20,21) for s in(1,-1)]
    if min(d)<.01: continue
    m=max(m,abs(series(x,t)-images(x,t)));k+=1
print("max |series - images| over 200 points:",m); assert m<2e-3
# leapfrog at CFL=1, mass-one discrete delta in velocity; compare local averages
M=400;dx=l/M;dt=dx/c;X=np.linspace(0,l,M+1)
vel=B*np.pi*c/l*np.sin(np.pi*X/l); vel[M//2]+=lam/dx
y0=np.zeros(M+1); y1=dt*vel; y1[[0,-1]]=0
steps=530
for _ in range(steps-1):
    y2=np.zeros(M+1); y2[1:-1]=y1[2:]+y1[:-2]-y0[1:-1]; y0,y1=y1,y2
T=steps*dt; e=0
for j in range(20,M-20,17):
    d=min(abs(abs(X[j]-(s*l/2+2*q*l))-c*T) for q in range(-5,6) for s in(1,-1))
    if d<4*dx: continue
    # CFL=1 scheme carries the point pulse on alternate nodes: average neighbours
    e=max(e,abs(.25*y1[j-1]+.5*y1[j]+.25*y1[j+1]-series(X[j],T)))
print("max |leapfrog - series|:",e); assert e<5e-3
# modal impulse: jump in momentum of each mode
print("PASS")
