import numpy as np
rho,tau,L,v=1.3,2.1,1.7,.9; c=np.sqrt(tau/rho)
n=np.arange(1,400001)
def B(l,e): return 4*v*L/(n**2*np.pi**2*c*np.sqrt(e))*np.sin(n*np.pi*l/L)*np.sin(n*np.pi*e/2/L)
def frac(l,e): return 8*L/(n**2*np.pi**2*e)*(np.sin(n*np.pi*l/L)*np.sin(n*np.pi*e/2/L))**2
E=.5*rho*v**2
for l,e in [(.5,.1),(.9,.3),(1.2,.02)]:
    b=B(l,e); En=rho*L/4*(n*np.pi*c/L*b)**2
    assert np.allclose(En/E,frac(l,e)); print('sum of fractions',frac(l,e).sum()); assert abs(frac(l,e).sum()-1)<1e-3
    # d'Alembert: y = (1/2c) * integral of the odd 2L-periodic extension of the initial velocity
    # exact antiderivative: sum over the images (centre 2kL+l with sign +, 2kL-l with sign -)
    G=lambda z: v/np.sqrt(e)*sum(sg*(np.clip(z-(2*k*L+sg*l-e/2),0,e)-(e if 2*k*L+sg*l<0 else 0)) for k in range(-6,7) for sg in (1,-1))
    for x,t in [(.3,.4),(1.1,2.3),(.77,3.9)]:
        dA=(G(x+c*t)-G(x-c*t))/(2*c)
        ser=(b*np.sin(n*np.pi*x/L)*np.sin(n*np.pi*c*t/L)).sum()
        print(x,t,dA,ser); assert abs(dA-ser)<1e-6
print('mode 7 at kL/7:',[frac(k*L/7,.05)[6] for k in range(1,7)])
l=.5
for e in (1e-1,1e-2,1e-3): print('eps',e,'low modes /(2eps/L sin^2):',(frac(l,e)[:5]/(2*e/L*np.sin(n[:5]*np.pi*l/L)**2)))
f=frac(l,.01); blk=lambda a:f[a:2*a].mean()
print('high-n block ratio (expect 1/4):',blk(20000)/blk(10000)); assert abs(blk(20000)/blk(10000)-.25)<.01
print('PASS')
