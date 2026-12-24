import sympy as sp, numpy as np
from scipy.integrate import quad
x=sp.symbols('x1:4',real=True); y=sp.symbols('y1:4',real=True)
r=sp.sqrt(sum((a-b)**2 for a,b in zip(x,y))); rs=sp.sqrt((x[0]-y[0])**2+(x[1]-y[1])**2+(x[2]+y[2])**2)
G=-1/(4*sp.pi*r)+1/(4*sp.pi*rs)
assert sp.simplify(sum(sp.diff(G,b,2) for b in y))==0 and sp.simplify(G.subs(y[2],0))==0
dn=-sp.diff(G,y[2]).subs(y[2],0); rho=sp.sqrt((x[0]-y[0])**2+(x[1]-y[1])**2+x[2]**2)
assert sp.simplify(dn-x[2]/(2*sp.pi*rho**3))==0
print("image G harmonic, zero on z=0, outward dG/dn = z/(2 pi |x-y|^3)")
for sg in (.5,1.,2.):
  for z in (.01,.5,3.):
    # independent: Hankel/Fourier solution, h-hat = exp(-s^2k^2/2), decaying mode exp(-kz)
    four=quad(lambda k:k*np.exp(-sg**2*k*k/2-k*z)/(2*np.pi),0,np.inf,epsabs=1e-13)[0]
    I=2*quad(lambda t:np.exp(-(t*t-z*z)/(2*sg**2))/t**2,z,z+12*sg,limit=400,points=[min(z+sg,z+2*sg)])[0]  # t^2=u+z^2
    c4=z/(4*np.pi*sg**2)*I; c2=2*c4
    print(f"sigma={sg} z={z}: Fourier {four:.8f}  with 1/(4 pi s^2) {c4:.8f}  as printed {c2:.8f}  h(0) {1/(2*np.pi*sg**2):.6f}")
    assert abs(four-c4)<1e-7
print("printed formula is exactly twice the true solution")
