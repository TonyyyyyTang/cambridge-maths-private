"""Film with air drag: finite-difference solution of mu u''+rho g=0, u(0)=0, mu u'(h)=-k u(h), against the formulae."""
import numpy as np, sympy as sp
def fd(mu,rho,g,h,k,N=400):
    d=h/N;A=np.zeros((N+1,N+1));b=np.zeros(N+1)
    A[0,0]=1
    for i in range(1,N): A[i,i-1:i+2]=[1,-2,1]; b[i]=-rho*g*d*d/mu
    A[N,N-2:]=[mu/(2*d),-4*mu/(2*d),3*mu/(2*d)+k]   # one-sided 2nd order (exact on quadratics)
    return np.linspace(0,h,N+1),np.linalg.solve(A,b)
for k in [0,0.3,2.0,50.,1e7]:
    mu,rho,g,h=0.8,1.4,9.81,0.6
    y,u=fd(mu,rho,g,h,k)
    f=rho*g*h/(2*mu)*(2*mu+k*h)/(mu+k*h)*y-rho*g*y**2/(2*mu)
    us=rho*g*h*h/(2*mu)/(1+k*h/mu)
    q=rho*g*h**3/(12*mu)*(4*mu+k*h)/(mu+k*h)
    w=np.ones(len(y));w[1:-1:2]=4;w[2:-1:2]=2
    Q=(y[1]/3*w*u).sum()
    assert np.allclose(u,f,atol=1e-7) and abs(u[-1]-us)<1e-7 and abs(Q-q)<1e-7
    wall=mu*(-3*u[0]+4*u[1]-u[2])/(2*y[1])
    assert abs(wall+k*u[-1]-rho*g*h)<1e-3
    print(f"k={k}: u_s={us:.6g} (FD {u[-1]:.6g}); Q={q:.6g} (FD {Q:.6g}); Q/(rho g h^3/mu)={q*mu/(rho*g*h**3):.6f}; wall+air drag/weight={(wall+k*u[-1])/(rho*g*h):.6f}")
