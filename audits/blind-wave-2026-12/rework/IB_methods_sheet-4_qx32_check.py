import numpy as np
from scipy.integrate import quad
# u = (1/2pi) int_0^{2pi} int_0^inf s(1+s^2)^{-3/2} h(x0+z0 s cos, y0+z0 s sin) ds dphi ; put 1/sqrt(1+s^2)=w in (0,1): s ds(1+s^2)^{-3/2} = dw
ph=(np.arange(400)+.5)*2*np.pi/400
xg,wg=np.polynomial.legendre.leggauss(1500); W=(xg+1)/2; wg=wg/2
def u(h,x0,y0,z0):
    s=np.sqrt(1-W**2)/W; S,P=np.meshgrid(s,ph,indexing='ij')
    return float(wg@h(x0+z0*S*np.cos(P),y0+z0*S*np.sin(P)).mean(1))
assert abs(quad(lambda s:s*(1+s*s)**-1.5,0,np.inf)[0]-1)<1e-9
h=lambda x,y:1/np.sqrt(1+x*x+y*y); ex=lambda x,y,z:1/np.sqrt(x*x+y*y+(1+z)**2)
for p in[(0,0,1),(1,2,.5),(3,-1,.01),(20,0,1.)]:
    print(p,u(h,*p),ex(*p)); assert abs(u(h,*p)-ex(*p))<2e-3
print("h=1 far away: u =",u(lambda x,y:1+0*x,1e6,0,1.)," -> no decay unless h->0")
h2=lambda x,y:np.tanh(3*x)*np.cos(y)
for z in(1e-1,1e-2,1e-3): print("z0",z,"|u-h| at (.3,.4):",abs(u(h2,.3,.4,z)-h2(.3,.4)))
assert abs(u(h2,.3,.4,1e-3)-h2(.3,.4))<1e-2
# bounds used: tail integral and max_z z/(D^2+z^2)^{3/2}=2/(3 sqrt3 D^2)
assert abs(quad(lambda s:s*(1+s*s)**-1.5,7,np.inf)[0]-1/np.sqrt(50))<1e-9
z=np.linspace(0,50,2000001); D=2.; assert abs((z/(D*D+z*z)**1.5).max()-2/(3*np.sqrt(3)*D*D))<1e-9; print("bounds OK")
