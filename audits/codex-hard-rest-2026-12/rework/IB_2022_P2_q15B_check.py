import numpy as np, sympy as sp
x=sp.symbols('x',positive=True)
f=2*sp.sin(2*sp.pi*x)   # a=1, m=hbar=1
c=lambda n:sp.simplify(sp.integrate(f*sp.sqrt(2)*sp.sin(n*sp.pi*x),(x,0,sp.Rational(1,2))))
cs=[c(n) for n in range(1,9)]; print("c_n:",cs)
assert cs[1]**2==sp.Rational(1,2) and all(v!=0 for v in cs[0::2]) and cs[3]==cs[5]==0
N=4000; n=np.arange(1,N+1); C=np.zeros(N); odd=n%2==1
k=n[odd]; C[odd]=2*np.sqrt(2)*.5*(np.sin((2-k)*np.pi/2)/((2-k)*np.pi)-np.sin((2+k)*np.pi/2)/((2+k)*np.pi)); C[1]=1/np.sqrt(2)
assert max(abs(C[i]-float(cs[i])) for i in range(8))<1e-12; print("norm",(C**2).sum()); assert abs((C**2).sum()-1)<1e-6
T=2/np.pi; g=np.linspace(0,1,401); X=np.sqrt(2)*np.sin(np.pi*np.outer(g,n))
E=n**2*np.pi**2/2
psi=lambda t:X@(C*np.exp(-1j*E*t))
F=np.where(g<=.5,2*np.sin(2*np.pi*g),0)
assert abs(psi(T)+F[::-1]).max()<2e-3 and abs(psi(2*T)-F).max()<2e-3
p=np.abs(psi(T))**2; print("P(left half,t=T) ~",p[g<=.5].mean()/2)
for t in (0,T,2*T): assert abs(abs(C[1]*np.exp(-1j*E[1]*t))**2-.5)<1e-12
# overlap of reflected state with initial state: modulus 1 only at t=T within (0,T]
ov=lambda t,C:abs(((-1.)**(n+1)*C**2*np.exp(-1j*E*t)).sum())
# overlap is continuous, so it approaches 1 near T; n=1,3 (both present) force t/T=j/4, so those times decide the matter
tau=np.arange(1,2161)/2400
o=np.array([ov(s*T,C) for s in tau]); print("this f: max |overlap| on (0,0.9T]:",o.max()," at T:",ov(T,C)); assert o.max()<.95 and ov(T,C)>.99999
q=[ov(s*T,C) for s in (.25,.5,.75)]; print("at T/4,T/2,3T/4:",q); assert max(q)<.95
D=np.zeros(N); D[0]=D[1]=1/np.sqrt(2); print("chi1+chi2 at T/3:",ov(T/3,D)); assert abs(ov(T/3,D)-1)<1e-9
