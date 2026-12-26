import numpy as np
# units mu0=1; Gauss-Legendre in (r,phi,z), vector cross products in Cartesians
def nodes(a,b,n): x,w=np.polynomial.legendre.leggauss(n); return (b-a)/2*x+(a+b)/2,(b-a)/2*w
def field(b,h,k,p,n=120,m=64):
    r,wr=nodes(0,b,n); z1,wz1=nodes(0,h,n); z=np.r_[-z1,z1]; wz=np.r_[wz1,wz1]
    ph=(np.arange(m)+.5)*2*np.pi/m
    R,P,Z=np.meshgrid(r,ph,z,indexing='ij'); W=wr[:,None,None]*(2*np.pi/m)*wz[None,None,:]*R
    X=np.stack([R*np.cos(P),R*np.sin(P),Z],-1); J=(k*R)[...,None]*np.stack([-np.sin(P),np.cos(P),0*P],-1)
    D=np.array(p)-X; d=np.linalg.norm(D,axis=-1)
    return (np.cross(J,D)*(W/d**3)[...,None]).sum((0,1,2))/4/np.pi,(J*(W/d)[...,None]).sum((0,1,2))/4/np.pi
for b,h,k in ((1,.5,2.),(.7,1.6,-1.),(2,.3,1.)):
    B,_=field(b,h,k,(0,0,0)); ex=k*h*(np.sqrt(h*h+b*b)-h); print(B,ex)
    assert abs(B[2]-ex)<2e-3*abs(ex) and np.hypot(B[0],B[1])<1e-10
    e=.05*min(b,h); A=field(b,h,k,(e,0,0),200,128)[1]   # B_z(0)=lim 2A_phi/r
    assert abs(2*A[1]/e-ex)<1e-2*abs(ex)
# long-solenoid limit mu0*k*b^2/2
assert abs(1e4*(np.sqrt(1e8+1)-1e4)-.5)<1e-4
print("PASS")
