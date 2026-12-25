# Test: B from the Biot-Savart integral satisfies curl B = mu0 j, div B = 0 (mu0=1) for
# j = curl((1-r^2)^2 zhat) in the unit ball, 0 outside (div j=0, j=0 on the boundary).
import numpy as np
g,w=np.polynomial.legendre.leggauss(40); s1,ws=np.polynomial.legendre.leggauss(12)
ph=np.arange(80)*2*np.pi/80
CT,PH=np.meshgrid(g,ph,indexing='ij'); ST=np.sqrt(1-CT**2)
n=np.stack([ST*np.cos(PH),ST*np.sin(PH),CT],-1).reshape(-1,3); wO=np.repeat(w,80)*2*np.pi/80
def j(p):
    r2=(p**2).sum(-1,keepdims=True)
    return np.where(r2<1,-4*(1-r2)*np.cross(p,[0,0,1.]),0)
def B(r):
    r=np.asarray(r,float)
    if r@r<1:   # polar coordinates about r: r'=r+s n; the 1/s^2 cancels
        b=n@r; R=-b+np.sqrt(b*b+1-r@r); out=0
        for a,c in zip(s1,ws):
            s=R*(a+1)/2; out=out+((c*R/2*wO)[:,None]*np.cross(j(r+s[:,None]*n),-n)).sum(0)
    else:
        out=0
        for a,c in zip(s1,ws):
            s=(a+1)/2; q=s*n; d=r-q
            out=out+(c/2*s*s*wO)@(np.cross(j(q),d)/np.linalg.norm(d,axis=1)[:,None]**3)
    return out/(4*np.pi)
h=1e-3
for r in ([.3,-.2,.4],[.1,.5,-.3],[0,.05,.6],[1.5,.4,-.8],[-1,1.7,.5]):
    J=np.array([(B(np.array(r)+h*e)-B(np.array(r)-h*e))/(2*h) for e in np.eye(3)]) # J[i,k]=d_i B_k
    curl=np.array([J[1,2]-J[2,1],J[2,0]-J[0,2],J[0,1]-J[1,0]])
    err=abs(curl-j(np.array(r))).max(); print(r,'curl B-j:',f'{err:.1e}','div B:',f'{abs(np.trace(J)):.1e}')
    assert err<1e-4 and abs(np.trace(J))<1e-4
