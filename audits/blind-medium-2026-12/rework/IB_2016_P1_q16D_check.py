import numpy as np
from scipy.integrate import quad
# eps0=1
mu,d=1.3,.8
phi=lambda x,y:-mu/(2*np.pi)*np.log(np.hypot(x,y)/np.hypot(x-2*d,y))
ys=np.linspace(-5,5,11); print('max |phi(d,y)|',abs(phi(d,ys)).max()); assert abs(phi(d,ys)).max()<1e-14
h=1e-5
Ex=-(phi(d+h,ys)-phi(d-h,ys))/(2*h); Ey=-(phi(d,ys+h)-phi(d,ys-h))/(2*h)
sig=lambda y:-mu*d/(np.pi*(d*d+y*y))
print('max|Ey|',abs(Ey).max(),' max|-Ex-sigma|',abs(-Ex-sig(ys)).max()); assert abs(-Ex-sig(ys)).max()<1e-8 and abs(Ey).max()<1e-9
Q=quad(sig,-np.inf,np.inf)[0]; print('total induced charge/length',Q,'expected',-mu); assert abs(Q+mu)<1e-9
F=mu**2/(4*np.pi*d)
# force on line from actual induced surface charge (no image used)
F1=mu*quad(lambda y:sig(y)*(-d)/(2*np.pi*(d*d+y*y)),-np.inf,np.inf)[0]
# force on conductor from sigma^2/2
F2=quad(lambda y:sig(y)**2/2,-np.inf,np.inf)[0]
print('F formula',F,' from sigma',F1,' reaction pressure',F2); assert abs(F-F1)<1e-9 and abs(F-F2)<1e-9
# field of induced charge cancels line field inside conductor
for x,y in ((1.5,.4),(3.,-1.)):
    ex=mu*x/(2*np.pi*(x*x+y*y))+quad(lambda v:sig(v)*(x-d)/(2*np.pi*((x-d)**2+(y-v)**2)),-np.inf,np.inf)[0]
    ey=mu*y/(2*np.pi*(x*x+y*y))+quad(lambda v:sig(v)*(y-v)/(2*np.pi*((x-d)**2+(y-v)**2)),-np.inf,np.inf)[0]
    print('E inside conductor',ex,ey); assert abs(ex)+abs(ey)<1e-7
