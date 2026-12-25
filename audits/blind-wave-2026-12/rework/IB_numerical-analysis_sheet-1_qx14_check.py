import sympy as sp, mpmath as mp, random
a,b,g=sp.symbols('alpha beta gamma')
H=sp.Matrix([[a,g],[0,b]])
P=sp.eye(2)
for k in range(1,9):
    P=(P*H).applyfunc(sp.expand)
    assert (P-sp.Matrix([[a**k,g*(a**k-b**k)/(a-b)],[0,b**k]])).applyfunc(sp.cancel)==sp.zeros(2)
    assert (P.subs(b,a)-sp.Matrix([[a**k,g*k*a**(k-1)],[0,a**k]])).applyfunc(sp.expand)==sp.zeros(2)
# 40-digit arithmetic: the iterates reach size 1e8, so double precision would leave visible rounding
mp.mp.dps=40; random.seed(0); peaks=[]; nrm=lambda v:max(abs(v[0]),abs(v[1]))
for A,B in [('.9','-.5'),('.95','.95'),('.99','.98'),('0','.7'),('0','0'),('-.9','.9')]:
    A,B=mp.mpf(A),mp.mpf(B); G=mp.mpf(10)**4; M=mp.matrix([[A,G],[0,B]]); rho=max(abs(A),abs(B))
    bb=mp.matrix([random.gauss(0,1) for _ in 'ab']); x0=mp.matrix([random.gauss(0,1) for _ in 'ab'])
    xs=mp.matrix([(bb[0]+G*bb[1]/(1-B))/(1-A),bb[1]/(1-B)]); assert nrm(M*xs+bb-xs)<1e-28
    x=x0.copy(); pk=mp.mpf(0); Hk=mp.eye(2)
    for k in range(1,5001):
        x=M*x+bb; e=nrm(x-xs); pk=max(pk,e)
        if k<=60:
            Hk=Hk*M; assert nrm(x-xs-Hk*(x0-xs))<1e-25
            assert abs(Hk[0,1])<=G*k*rho**(k-1)*(1+mp.mpf('1e-30'))
    assert e<1e-12; peaks.append((float(A),float(B),float(nrm(x0-xs)),float(pk),float(e)))
print("PASS: H^k symbolic k<=8 (both cases), error identity, bound, convergence")
print("(alpha,beta,initial error,peak error,error at k=5000):"); [print(q) for q in peaks]
