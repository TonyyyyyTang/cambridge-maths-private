import sympy as sp, numpy as np
x,t=sp.symbols('x t',real=True); h,m,k1,k2,al,E0,V0=sp.symbols('hbar m k1 k2 alpha E V0',positive=True); I=sp.I
a,b,u=[sp.Function(n,real=True)(x,t) for n in 'abu']
P,Pc=a+I*b,a-I*b
Ht=lambda f:-h**2/(2*m)*sp.diff(f,x,2)+u*f
cur=lambda f,fc:h/(2*m*I)*(fc*sp.diff(f,x)-f*sp.diff(fc,x))
assert sp.simplify(sp.expand(Ht(P)/(I*h)*Pc-P*Ht(Pc)/(I*h)+sp.diff(cur(P,Pc),x)))==0
Rr,Ri,Tr,Ti=sp.symbols('Rr Ri Tr Ti',real=True); R,Rc,T,Tc=Rr+I*Ri,Rr-I*Ri,Tr+I*Ti,Tr-I*Ti
e=lambda k:sp.exp(I*k*x)
assert sp.simplify(sp.expand(cur(e(k1)+R*e(-k1),e(-k1)+Rc*e(k1)))-h*k1/m*(1-Rr**2-Ri**2))==0
assert sp.simplify(sp.expand(cur(T*e(k2),Tc*e(-k2)))-h*k2/m*(Tr**2+Ti**2))==0
print("continuity and asymptotic currents: ok")
lam=2*m*al/h**2; r,tt=sp.symbols('r tt')
s=sp.solve([1+r-tt, I*k2*tt-I*k1*(1-r)+lam*tt],[r,tt],dict=True)[0]
D=(k1+k2)**2+lam**2
assert sp.simplify(s[tt]-2*k1/(k1+k2-I*lam))==0 and sp.simplify(s[r]-(k1-k2+I*lam)/(k1+k2-I*lam))==0
Pref=sp.simplify(s[r]*sp.conjugate(s[r])); Ptr=sp.simplify(k2/k1*s[tt]*sp.conjugate(s[tt]))
assert sp.simplify(Pref-((k1-k2)**2+lam**2)/D)==0 and sp.simplify(Ptr-4*k1*k2/D)==0 and sp.simplify(Pref+Ptr-1)==0
A,B=sp.sqrt(E0),sp.symbols('B',positive=True) # B=sqrt(E-V0)
sub={k1:sp.sqrt(2*m)*A/h,k2:sp.sqrt(2*m)*B/h}
g=2*m*al**2/h**2
assert sp.simplify(Ptr.subs(sub)-4*A*B/((A+B)**2+g))==0 and sp.simplify(Pref.subs(sub)-((A-B)**2+g)/((A+B)**2+g))==0
print("R, T and probabilities, sum to 1, energy form: ok")
# independent regularisation: square well of width w and depth alpha/w on (-w/2,w/2); hbar=m=1
def num(E,V,al_,w):
    q1=np.sqrt(2*E);q2=np.sqrt(2*(E-V)); psi=np.array([1,1j*q2],complex) # T=1 at x=+w/2
    def back(v,q,L): return np.array([v[0]*np.cos(q*L)-v[1]*np.sin(q*L)/q, v[0]*q*np.sin(q*L)+v[1]*np.cos(q*L)])
    psi=back(psi,np.sqrt(2*(E-V+al_/w)),w/2); psi=back(psi,np.sqrt(2*(E+al_/w)),w/2)
    Ain=(psi[0]+psi[1]/(1j*q1))/2; Bout=(psi[0]-psi[1]/(1j*q1))/2
    return abs(Bout/Ain)**2, q2/q1/abs(Ain)**2
for E,V,al_ in [(2,1,.7),(1.3,1.2,2.),(5,.5,1.1)]:
    a1,b1=np.sqrt(E),np.sqrt(E-V); d=(a1+b1)**2+2*al_**2
    er=[abs(num(E,V,al_,w)[0]-((a1-b1)**2+2*al_**2)/d)+abs(num(E,V,al_,w)[1]-4*a1*b1/d) for w in (1e-3,1e-4,1e-5)]
    assert er[0]>er[1]>er[2] and er[2]<1e-4
print("narrow-well limit converges to the formulae: ok")
print("PASS IB_2015_P1_q15D")
