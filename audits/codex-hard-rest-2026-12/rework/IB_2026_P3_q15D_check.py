import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
# (a) covariant law -> 3-vector form, metric (+---)
c,q,g=sp.symbols('c q gamma',positive=True)
E=sp.Matrix(sp.symbols('E1:4'));B=sp.Matrix(sp.symbols('B1:4'));u=sp.Matrix(sp.symbols('u1:4'))
Fm=sp.zeros(4)
for i in range(3):
    Fm[i+1,0]=E[i]/c;Fm[0,i+1]=-E[i]/c
    for j in range(3): Fm[i+1,j+1]=-sum(sp.LeviCivita(i,j,k)*B[k] for k in range(3))
Ul=sp.Matrix([g*c]+[-g*x for x in u]); R=q*Fm*Ul/g
assert sp.simplify(R[1:,0]-q*(E+u.cross(B)))==sp.zeros(3,1); assert sp.simplify(R[0]*c-q*E.dot(u))==0
low=sp.diag(1,-1,-1,-1)*Fm*sp.diag(1,-1,-1,-1)
print("F_mn F^mn =",sp.simplify(sum(low[i,j]*Fm[i,j] for i in range(4) for j in range(4))))
# (b)(i)
def boost(E,B,v,c):
    s=np.linalg.norm(v);n=v/s;G=1/np.sqrt(1-s*s/c**2)
    return G*(E+np.cross(v,B))-(G-1)*E.dot(n)*n, G*(B-np.cross(v,E)/c**2)-(G-1)*B.dot(n)*n
c=1.;q=-1.3;m=.7
def run(E0,B0,u0):
    E=np.array([E0,0,0]);B=np.array([0,0,B0]);v=np.cross(E,B)/B0**2;V=E0/B0
    Ep,Bp=boost(E,B,v,c);Bq=np.sqrt(B0**2-E0**2/c**2)
    assert abs(Ep).max()<1e-13 and abs(Bp-[0,0,Bq]).max()<1e-13
    Gv=1/np.sqrt(1-V*V)
    # initial velocity in S' -> lab (frame velocity -V y)
    D=1-V*u0[1]; u=np.array([u0[0]/Gv/D,(u0[1]-V)/D,0]);G=1/np.sqrt(1-u@u);p0=G*m*u
    up=np.hypot(*u0);Gu=1/np.sqrt(1-up**2);Om=abs(q)*Bq/(Gu*m);Rad=Gu*m*up/(abs(q)*Bq)
    def f(t,s):
        p=s[3:];u=p/np.sqrt(m*m+p@p);return np.r_[u,q*(E+np.cross(u,B))]
    T=Gv*2*np.pi/Om
    s=solve_ivp(f,(0,3*T),np.r_[0,0,0,p0],rtol=1e-11,atol=1e-12,t_eval=np.linspace(0,3*T,601))
    X=s.y[0];Y=Gv*(s.y[1]+V*s.t)     # S' coordinates
    A=np.c_[X,Y,np.ones_like(X)];sol=np.linalg.lstsq(A,X**2+Y**2,rcond=None)[0]
    r=np.sqrt(sol[2]+(sol[0]**2+sol[1]**2)/4); res=abs(np.hypot(X-sol[0]/2,Y-sol[1]/2)-Rad).max()
    drift=(s.y[:2,-1]-s.y[:2,0])/(3*T)
    print(f"E/cB={V}: radius fit {r:.9f} formula {Rad:.9f} dev {res:.1e}; mean lab velocity {drift} ExB/B^2 {v[:2]}")
    assert res<1e-7 and abs(drift-v[:2]).max()<1e-8
run(.02,1.,(.3,.1));run(.8,1.5,(.5,-.6))
