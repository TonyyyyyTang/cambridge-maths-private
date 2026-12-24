import sympy as sp, numpy as np
eta,sig,R,w,rho,p=sp.symbols('eta sigma R omega rho phi',positive=True)
pos=lambda s:sp.Matrix([s*sp.cos(p),s*sp.sin(p),0]); vel=lambda s:sp.Matrix([-w*s*sp.sin(p),w*s*sp.cos(p),0])
hoop=(pos(R).cross(vel(R))/2*eta*R).applyfunc(lambda q:sp.integrate(sp.simplify(q),(p,0,2*sp.pi)))
disc=(pos(rho).cross(vel(rho))/2*sig*rho).applyfunc(lambda q:sp.integrate(sp.simplify(q),(p,0,2*sp.pi),(rho,0,R)))
print("hoop",hoop.T,"disc",disc.T); assert hoop[2]==sp.pi*eta*w*R**3 and disc[2]==sp.pi*sig*w*R**4/4
# full integral for A (mu0/4pi=1, all constants 1) against m x x/r^3, sign and rate
P=np.linspace(0,2*np.pi,2000,endpoint=False); dP=P[1]
def Ahoop(X):
    q=np.array([np.cos(P),np.sin(P),0*P]).T; v=np.array([-np.sin(P),np.cos(P),0*P]).T
    return (v/np.linalg.norm(X-q,axis=1)[:,None]).sum(0)*dP
gx,gw=np.polynomial.legendre.leggauss(40); s=(gx+1)/2; gw=gw/2
def Adisc(X):
    return sum(W*S*S*(np.array([-np.sin(P),np.cos(P),0*P]).T/np.linalg.norm(X-S*np.array([np.cos(P),np.sin(P),0*P]).T,axis=1)[:,None]).sum(0)*dP for S,W in zip(s,gw))
u=np.array([.48,-.6,.64])
for nm,A,m in(("hoop",Ahoop,np.pi),("disc",Adisc,np.pi/4)):
    err=[]
    for r in(10,20,40):
        X=r*u/np.linalg.norm(u); D=np.cross([0,0,m],X)/r**3; err.append(np.linalg.norm(A(X)-D)/np.linalg.norm(D))
    print(nm,"relative error at r=10,20,40:",err); assert err[-1]<1e-3 and err[1]<err[0]/3.5
    X=np.array([1.3,.4,.7]);h=1e-4; d=sum((A(X+h*e)-A(X-h*e))[j]/(2*h) for j,e in enumerate(np.eye(3))); print(nm,"div A near source:",d); assert abs(d)<1e-6
