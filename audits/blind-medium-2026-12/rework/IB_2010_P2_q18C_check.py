import numpy as np
N=400; t=np.arange(N)*2*np.pi/N; dt=2*np.pi/N
def c(k):
    if k==1: r=np.stack([np.cos(t),np.sin(t)+.2*np.cos(2*t),.3*np.sin(3*t)],-1); d=np.stack([-np.sin(t),np.cos(t)-.4*np.sin(2*t),.9*np.cos(3*t)],-1)
    else: r=np.stack([1.9+.6*np.cos(t),.4+.3*np.sin(2*t),1.2+.8*np.sin(t)],-1); d=np.stack([-.6*np.sin(t),.6*np.cos(2*t),.8*np.cos(t)],-1)
    return r,d*dt
r1,d1=c(1); r2,d2=c(2)
A=lambda p:(d2/np.linalg.norm(p-r2,axis=1)[:,None]).sum(0)
def Bf(p): D=p-r2; return (np.cross(d2,D)/np.linalg.norm(D,axis=1)[:,None]**3).sum(0)
p=np.array([.3,-.2,.5]); e=1e-4
J=np.array([(A(p+e*u)-A(p-e*u))/2/e for u in np.eye(3)])  # J[i,j]=d_i A_j
curl=np.array([J[1,2]-J[2,1],J[2,0]-J[0,2],J[0,1]-J[1,0]])
print("div A",np.trace(J)," curl A - B",abs(curl-Bf(p)).max()); assert abs(np.trace(J))<1e-7 and abs(curl-Bf(p)).max()<1e-6
def force(ra,da,rb,db):
    D=ra[:,None]-rb[None]; q=np.linalg.norm(D,axis=-1)[...,None]
    E=np.cross(da[:,None],np.cross(db[None],D)/q**3)
    S=-(da@db.T)[...,None]*D/q**3
    return E.sum((0,1)),S.sum((0,1)),np.cross(ra[:,None],E).sum((0,1)),E
F12,S12,T12,E12=force(r1,d1,r2,d2); F21,S21,T21,E21=force(r2,d2,r1,d1)
print("F12",F12,"\nF21",F21,"\nsymmetric form",S12,"\ntorque sum",T12+T21)
assert np.linalg.norm(F12)>1e-2 and abs(F12+F21).max()<1e-9 and abs(F12-S12).max()<1e-9 and abs(T12+T21).max()<1e-9
print("elementwise max |dF12+dF21| / max|dF12|:",abs(E12+E21.transpose(1,0,2)).max()/abs(E12).max())
print("PASS")
