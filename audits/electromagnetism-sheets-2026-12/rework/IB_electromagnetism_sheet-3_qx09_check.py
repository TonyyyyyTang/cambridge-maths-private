"""Audit check: energy-momentum tensors (sheet 3 Q9). eta=diag(-1,1,1,1)."""
import sympy as sp
c,mu0=sp.symbols('c mu0',positive=True); t,x,y,z=X=sp.symbols('t x y z',real=True)
eta=sp.diag(-1,1,1,1); R=range(4)
d=lambda m,f:sp.diff(f,t)/c if m==0 else sp.diff(f,X[m])
up=lambda m,f:eta[m,m]*d(m,f)
# (a) identity d_nu T^{mu nu} = (d^mu Phi) box Phi for arbitrary Phi
P=sp.Function('P')(*X); box=sum(up(m,d(m,P)) for m in R); K=sum(up(m,P)*d(m,P) for m in R)
for m in R:
    div=sum(d(n,up(m,P)*up(n,P)-eta[m,n]*K/2) for n in R)
    assert sp.expand(div-up(m,P)*box)==0
print('(a) ok')
# (b) fields from arbitrary potentials: A_mu=(-phi/c,A), F=dA-dA
phi=sp.Function('phi')(*X); A=[sp.Function('A%d'%i)(*X) for i in (1,2,3)]
Al=[-phi/c]+A
Fd=sp.Matrix(4,4,lambda m,n:d(m,Al[n])-d(n,Al[m])); Fu=eta*Fd*eta; Fm=eta*Fd   # F^{mn}, F^m_n
E=[-sp.diff(phi,X[i])-sp.diff(A[i-1],t) for i in (1,2,3)]
B=[sp.diff(A[2],y)-sp.diff(A[1],z),sp.diff(A[0],z)-sp.diff(A[2],x),sp.diff(A[1],x)-sp.diff(A[0],y)]
assert all(sp.expand(c*Fu[0,i]-E[i-1])==0 for i in (1,2,3))
assert all(sp.expand(q)==0 for q in (Fu[2,3]-B[0],Fu[3,1]-B[1],Fu[1,2]-B[2]))
S2=sum(Fd[r,s]*Fu[r,s] for r in R for s in R)
Td=((Fd*eta*Fd.T-eta*S2/4)/mu0)            # F_{m r} F_n^r
w=(sum(e*e for e in E)/c**2+sum(b*b for b in B))/(2*mu0)
S=[(E[1]*B[2]-E[2]*B[1])/mu0,(E[2]*B[0]-E[0]*B[2])/mu0,(E[0]*B[1]-E[1]*B[0])/mu0]
assert sp.expand(Td[0,0]-w)==0 and all(sp.expand(Td[0,i]+S[i-1]/c)==0 for i in (1,2,3)); print('T00=w, T0i=-S_i/c ok')
j=[sum(d(n,Fu[m,n]) for n in R)/mu0 for m in R]   # d_nu F^{mu nu}=mu0 j^mu
J=j[1:]
curlB=[sp.diff(B[2],y)-sp.diff(B[1],z),sp.diff(B[0],z)-sp.diff(B[2],x),sp.diff(B[1],x)-sp.diff(B[0],y)]
assert all(sp.expand(curlB[i]-sp.diff(E[i],t)/c**2-mu0*J[i])==0 for i in range(3))
assert sp.expand(sum(sp.diff(E[i],X[i+1]) for i in range(3))-mu0*c*j[0])==0; print('sourced Maxwell eqs ok')
Tu=eta*Td*eta
for m in R:
    assert sp.expand(sum(d(n,Tu[m,n]) for n in R)+sum(Fm[m,n]*j[n] for n in R))==0
print('div T = -F j ok')
poy=sp.diff(w,t)+sum(sp.diff(S[i],X[i+1]) for i in range(3))+sum(E[i]*J[i] for i in range(3))
assert sp.expand(poy)==0
assert sp.expand(c*(sum(d(n,Tu[0,n]) for n in R)+sum(Fm[0,n]*j[n] for n in R))-poy)==0; print('Poynting theorem = c*(mu=0) ok')
