# Simulate the half-line wave equation by leapfrog (no use of f,g), and compare its energy with c^2 int f'^2.
import numpy as np
if not hasattr(np,"trapezoid"): np.trapezoid=np.trapz
c=1.7; h=0.005; X=40.0; x=np.arange(0,X+h/2,h); dt=0.8*h/c
# f chosen; initial data y=f(x)-f(-x), y_t=c(f'(x)-f'(-x))
f=lambda s: np.exp(-(s-3)**2)+0.4*np.exp(-2*(s+2)**2)
fp=lambda s: -2*(s-3)*np.exp(-(s-3)**2)-1.6*(s+2)*np.exp(-2*(s+2)**2)
s=np.linspace(-40,40,400001); pred=c**2*np.trapezoid(fp(s)**2,s)
def exact(t): return f(x+c*t)-f(c*t-x)
lap=lambda u: np.concatenate([[0],(u[2:]-2*u[1:-1]+u[:-2]),[0]])
u0=exact(0); r2=(c*dt/h)**2
u1=u0+dt*c*(fp(x)-fp(-x))+0.5*r2*lap(u0); u1[0]=0
E=[];err=0;n=1;N=int(8/dt)
while n<N:
    u2=2*u1-u0+r2*lap(u1); u2[0]=0
    if n%(N//8)==0:
        yt=(u2-u0)/(2*dt); yx=np.gradient(u1,h)
        E.append(np.trapezoid(.5*yt**2+.5*c*c*yx**2,x)); err=max(err,abs(u1-exact(n*dt)).max())
    u0,u1=u1,u2; n+=1
print("simulated energies",np.round(E,5)); print("c^2 int f'^2      ",round(pred,5)); print("max |simulation-(f(x+ct)-f(ct-x))|",err)
assert max(abs(np.array(E)-pred))<1e-3*pred and err<1e-3
print("PASS")
