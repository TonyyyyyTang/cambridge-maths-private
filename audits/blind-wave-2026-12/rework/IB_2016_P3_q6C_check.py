import numpy as np
from scipy.optimize import minimize
R=1.7
def L(p,z): return np.sqrt(np.diff(z)**2+R**2*np.diff(p)**2).sum()
for (pa,za,pb,zb) in [(0.3,-1,2.4,2.5),(1.0,2,-1.6,-1.0)]:
    n=30; z=np.linspace(za,zb,n+1); line=pa+(pb-pa)*(z-za)/(zb-za)
    rng=np.random.default_rng(1)
    F=lambda x:L(np.r_[pa,x,pb],z)
    o=minimize(F,line[1:-1]+rng.normal(0,.3,n-1),method='BFGS',options=dict(maxiter=3000,gtol=1e-9))
    p=np.r_[pa,o.x,pb]; exact=np.hypot(zb-za,R*(pb-pa))
    print('max dev from straight line',abs(p-line).max(),'length',o.fun,'formula',exact)
    assert abs(p-line).max()<1e-4 and abs(o.fun-exact)<1e-8
    pitch=2*np.pi/((p[-1]-p[0])/(zb-za)); slope=np.polyfit(z,p,1)[0]
    assert abs(2*np.pi/slope-pitch)<1e-3; print('pitch',pitch,'fitted',2*np.pi/slope)
    # winding the other way / extra turns is longer when |dphi|<pi
    assert all(np.hypot(zb-za,R*(pb-pa+2*np.pi*k))>exact for k in (-2,-1,1,2))
print('OK')
