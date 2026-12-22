from sympy import *
import mpmath as mp
a,b,c,d,e,f=symbols('a b c d e f'); k,K,L=symbols('k K L',positive=True)
lam=K/(I*k); C,S=cosh(K*L),sinh(K*L)
x=symbols('x',real=True)
p1=a*exp(I*k*x)+c*exp(-I*k*x); p2=e*cosh(K*x)+f*sinh(K*x); p3=d*exp(I*k*(x-L))+b*exp(-I*k*(x-L))
eqs=[(p1-p2).subs(x,0),diff(p1-p2,x).subs(x,0),(p2-p3).subs(x,L),diff(p2-p3,x).subs(x,L)]
sol=solve(eqs,[c,d,e,f],dict=True)[0]
D=C-(lam+1/lam)*S/2; r=(lam-1/lam)*S/2
z=lambda ex:simplify(expand(together(ex.rewrite(exp))))
assert z(sol[c]*D-(b+r*a))==0 and z(sol[d]*D-(a+r*b))==0
D2=expand(C**2+Rational(1,4)*(K/k-k/K)**2*S**2)
assert z(expand(D*(C+(lam+1/lam)*S/2))-D2)==0      # conj D: lambda -> -lambda
assert z(D2-1-(K**2+k**2)**2*S**2/(4*k**2*K**2))==0
assert z(D2-1+r**2)==0                                # |D|^2 = 1+|r|^2, r imaginary
mp.mp.dps=40
def coef(eps,U,L,A,B):
    k=mp.sqrt(eps);K=mp.sqrt(U-eps);l=K/(1j*k);C=mp.cosh(K*L);S=mp.sinh(K*L)
    M=mp.matrix([[1,0,-1,0],[-1,0,0,-l],[0,-1,C,S],[0,-1,l*S,l*C]])
    return mp.lu_solve(M,mp.matrix([-A,-A,B,-B]))
for eps,U,Ln in ((0.3,1,2),(2,5,0.7),(4.9,5,3)):
    eps,U,Ln=map(mp.mpf,map(str,(eps,U,Ln)))
    A,B=mp.mpc(1,2),mp.mpc(-0.5,0.3); v=coef(eps,U,Ln,A,B)
    assert abs(abs(v[0])**2+abs(v[1])**2-abs(A)**2-abs(B)**2)<1e-30
    v=coef(eps,U,Ln,1,0); K_=mp.sqrt(U-eps)
    assert abs(abs(v[1])**2-1/(1+U**2*mp.sinh(K_*Ln)**2/(4*eps*(U-eps))))<1e-30
    errs=[]
    for KL in (5,10,20):
        LL=KL/K_; T=1/(1+U**2*mp.sinh(KL)**2/(4*eps*(U-eps)))
        errs.append(abs(T/(16*eps*(U-eps)/U**2*mp.exp(-2*KL))-1))
    assert errs[0]<3e-3 and errs[1]<1e-7 and errs[2]<1e-15
print("PASS c, d, flux identity, exact T and large-L asymptote")
