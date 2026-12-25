import numpy as np
rho,U=1.3,1.7
gx,gw=np.polynomial.legendre.leggauss(40)
# (iii) on two genuine steady Euler flows, over the surface of an off-centre ball of fluid
def surf(cen,rad,flow):
    tot=np.zeros(3); mom=np.zeros(3)
    for ct,w in zip(gx,gw):
        for ph in np.arange(80)*2*np.pi/80:
            st=np.sqrt(1-ct*ct); n=np.array([st*np.cos(ph),st*np.sin(ph),ct])
            u,p=flow(cen+rad*n); dS=rad**2*w*2*np.pi/80
            tot+=(p*n+rho*(n@u)*u)*dS; mom+=rho*(n@u)*u*dS
    return tot,mom
def pot(X):                         # potential flow past unit sphere
    r=np.linalg.norm(X); e=np.array([0,0,1.])
    u=U*(e*(1+.5/r**3)-1.5*X[2]*X/r**5); return u,5-.5*rho*u@u
def hill(X):                        # interior of Hill's vortex (rotational): psi=-(3U/4)s^2(1-r^2)
    x,y,z=X; s2=x*x+y*y; A=-.75*U
    u=np.array([A*2*z*x,A*2*z*y,A*(2-2*(z*z+s2)-2*s2)])  # u_s=-psi_z/s, u_z=psi_s/s
    psi=A*s2*(1-s2-z*z)
    return u,3-.5*rho*u@u+rho*(-10*A)*psi*HS             # Bernoulli function H=H(psi), dH/dpsi=omega/s
def curl_check():
    global HS
    X=np.array([.3,.1,.25]); h=1e-4
    for HS in (1,-1):
        g=lambda i:[(q-w)/(2*h) for q,w in zip(hill(X+h*np.eye(3)[i]),hill(X-h*np.eye(3)[i]))]
        G=[g(i) for i in range(3)]; u=hill(X)[0]
        res=rho*sum(u[i]*G[i][0] for i in range(3))+np.array([G[i][1] for i in range(3)])
        dv=sum(G[i][0][i] for i in range(3))
        if np.abs(res).max()<1e-6 and abs(dv)<1e-6: return True
    return False
assert curl_check(); print("Hill vortex satisfies Euler, HS sign",HS)
for nm,c,r,fl in (("potential",np.array([1.,.4,1.5]),.7,pot),("Hill",np.array([.2,-.1,.3]),.4,hill)):
    t,m=surf(c,r,fl); print(nm,"int(p n+rho u.n u)=",np.round(t,10)," momentum part alone",np.round(m,4)); assert np.abs(t).max()<1e-8
# (ii),(iv): sheet flux and momentum flux through sphere radius r, layer of conical sheet about angle alpha
A=.8
for al in (.4,np.pi/2,2.2,np.pi-.3):
    r=400.; d=A/(2*np.pi*r*np.sin(al)); ph=np.arange(64)*2*np.pi/64
    q=al+gx*d/(2*r)*1.0; w=gw*d/(2*r)
    Q=np.sum(w*r*r*np.sin(q))*2*np.pi*U
    Mz=rho*U*U*2*np.pi*r*r*np.sum(w*np.sin(q)*np.cos(q))
    Mx=np.sum(np.cos(ph))
    print("alpha %.3f Q/(AU)=%.6f force=%.6f  rho U^2 A(1-cos a)=%.6f"%(al,Q/(A*U),rho*U*U*A-Mz,rho*U*U*A*(1-np.cos(al))))
    assert abs(Q/(A*U)-1)<1e-5 and abs(rho*U*U*A-Mz-rho*U*U*A*(1-np.cos(al)))<1e-4 and abs(Mx)<1e-12
print("PASS")
