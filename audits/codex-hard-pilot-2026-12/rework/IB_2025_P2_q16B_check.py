import sympy as sp, numpy as np
x,y,z,b1,b2,p,t=sp.symbols('x y z b1 b2 phi t',real=True); r,R,m,g,I,L=sp.symbols('r R m g I L',positive=True); z0=sp.Symbol('z0',real=True)
X=(x,y,z)
curl=lambda A:[sp.diff(A[2],y)-sp.diff(A[1],z),sp.diff(A[0],z)-sp.diff(A[2],x),sp.diff(A[1],x)-sp.diff(A[0],y)]
div=lambda A:sum(sp.diff(A[i],X[i]) for i in range(3))
A=[[-b1*y,b1*x,0],[-b2*y*z,b2*x*z,0]]; B=[curl(a) for a in A]; print("B1,B2 =",B)
loop={x:r*sp.cos(p),y:r*sp.sin(p)}
dl_cw=sp.Matrix([r*sp.sin(p),-r*sp.cos(p),0])   # clockwise from above, per dphi
Phi=[];F=[]
for a,b in zip(A,B):
    assert div(b)==0 and curl(b)==[0,0,0]
    f_line=sp.integrate(sum((sp.sympify(a[i]).subs(loop)*(-dl_cw[i])) for i in range(3)),(p,0,2*sp.pi))
    s=sp.Symbol('s',positive=True)
    f_surf=sp.integrate(sp.sympify(b[2]).subs({x:s*sp.cos(p),y:s*sp.sin(p)})*s,(s,0,r),(p,0,2*sp.pi))
    assert sp.simplify(f_line-f_surf)==0; Phi.append(sp.simplify(f_line))
    v=dl_cw.cross(sp.Matrix(b).subs(loop)); F.append([sp.simplify(I*sp.integrate(sp.expand(c),(p,0,2*sp.pi))) for c in v])
print("fluxes",Phi,"\nforces for clockwise I",F)
# Lenz + force
V=sp.Symbol('V',real=True)
Icw=sp.diff(Phi[1],z)*V/R; Fz=sp.simplify(F[1][2].subs(I,Icw)); print("I_cw =",Icw," F_z =",Fz)
kap=4*sp.pi**2*r**4*b2**2/R; assert sp.simplify(Fz+kap*V)==0
k=sp.Symbol('kappa',positive=True)
Z=z0-m*g*t/k+m**2*g/k**2*(1-sp.exp(-k*t/m))
assert sp.simplify(m*sp.diff(Z,t,2)+m*g+k*sp.diff(Z,t))==0 and Z.subs(t,0)==z0 and sp.diff(Z,t).subs(t,0)==0
VT=m*g/kap; assert sp.simplify(Icw.subs(V,-VT)**2*R-m*g*VT)==0; print("terminal speed",VT,"; I^2R = m g v_T")
# RL circuit integrated numerically: R->small approaches SHM about z0-mg/K, K=4pi^2 r^4 b2^2/L ; energy balance
def run(Rn,Ln,T,n=200000):
    a=2*np.pi*.3**2*1.7; mm,gg=.2,9.8; h=T/n; s=np.array([0.,0.,0.]); zs=[]   # z,v,J(anticlockwise)
    f=lambda s:np.array([s[1],-gg+a*s[2]/mm,(-a*s[1]-Rn*s[2])/Ln])
    for _ in range(n):
        k1=f(s);k2=f(s+h/2*k1);k3=f(s+h/2*k2);k4=f(s+h*k3);s=s+h/6*(k1+2*k2+2*k3+k4);zs.append(s[0])
    return np.array(zs),s,a,mm,gg
Ln=.5; zs,s,a,mm,gg=run(0,Ln,3); K=a*a/Ln; T=np.linspace(0,3,200001)[1:]
assert np.abs(zs-(-(mm*gg/K)*(1-np.cos(np.sqrt(K/mm)*T)))).max()<1e-8; print("R=0: oscillation confirmed; sign of flux force restoring")
zs,s,a,mm,gg=run(1.,1e-3,4); assert abs(s[1]+mm*gg*1./a**2)<1e-3*abs(s[1]); print("R>0, small L: terminal velocity confirmed",s[1])
