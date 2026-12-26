import sympy as sp, numpy as np
x,y,z,t=sp.symbols('x y z t',real=True); X=(x,y,z)
E0,w,c,mu=sp.symbols('E0 omega c mu0',positive=True); eps=1/(mu*c**2)
curl=lambda F:sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z),sp.diff(F[0],z)-sp.diff(F[2],x),sp.diff(F[1],x)-sp.diff(F[0],y)])
div=lambda F:sum(sp.diff(F[i],X[i]) for i in range(3))
kh=sp.Matrix([2,3,6])/7; n1=sp.Matrix([3,-6,2])/7; n2=kh.cross(n1)
ph=(w/c)*kh.dot(sp.Matrix(X))-w*t
Z=lambda M:all(sp.simplify(a)==0 for a in M)
fields={'complex linear':(E0*sp.exp(sp.I*ph)*n1),'real linear':E0*sp.cos(ph)*n1,'real circular':E0*(sp.cos(ph)*n1+sp.sin(ph)*n2)}
for name,E in fields.items():
    B=kh.cross(E)/c
    assert Z([div(E),div(B)]) and Z(curl(E)+sp.diff(B,t)) and Z(curl(B)-sp.diff(E,t)/c**2)
    print(name,'satisfies all four Maxwell equations with general k')
    if 'real' in name:
        S=E.cross(B)/mu; u=eps*E.dot(E)/2+B.dot(B)/(2*mu)
        assert sp.simplify(div(S)+sp.diff(u,t))==0
        print('   S.k =',sp.simplify(S.dot(kh)),'; dS/dt=0:',Z(sp.diff(S,t)))
# slab flux, linear, k||z: surface integral against direct numerical d/dt of energy (c=mu0=E0=A=1)
def energy(T,z1,z2,k=1.7):
    g,wt=np.polynomial.legendre.leggauss(40); zz=(z2-z1)/2*g+(z1+z2)/2
    return (z2-z1)/2*np.sum(wt*np.cos(k*(zz-T))**2)
k=1.7
for T,z1,z2 in ((.3,.2,1.1),(1.9,-.4,2.)):
    h=1e-5; rhs=-(energy(T+h,z1,z2)-energy(T-h,z1,z2))/(2*h)
    lhs=np.sin(k*(z2-z1))*np.sin(2*k*T-k*(z1+z2)); print('slab flux formula',lhs,'-dU/dt',rhs); assert abs(lhs-rhs)<1e-8
