import sympy as sp, numpy as np
n=sp.symbols('n',positive=True); a,b,m,M=sp.symbols('a b m M')
def Eint(g,N): # exact E over joint density of (min,max) of N uniforms on (1,2), theta=1
    f=N*(N-1)*(M-m)**(N-2); return sp.integrate(sp.integrate(sp.expand(g*f),(m,1,M)),(M,1,2))
for N in(2,3,5):
    T=(m+M)/3; U=(2*N+1)*m-(N+2)*M; S=(N+1)*(m+2*M)/(5*N+4)
    assert Eint(T,N)==1 and Eint(U,N)==0 and Eint(S,N)==1
    c=Eint(T*U,N); assert c==sp.Rational(N-1,3*(N+1)*(N+2))
    vT=Eint(T**2,N)-1; vS=Eint(S**2,N)-1
    assert vT==sp.Rational(2,9*(N+1)*(N+2)) and vS==sp.Rational(1,(N+2)*(5*N+4)) and vS<vT
    print("n=%d  E(hat U)=%s  Var hat=%s  Var improved=%s  Var(2X1/3)=%s"%(N,c,vT,vS,sp.Rational(1,27)))
rng=np.random.default_rng(0); x=rng.uniform(3,6,(400000,4)); lo,hi=x.min(1),x.max(1)
i=(abs(lo-3.3)<.05)&(abs(hi-5.5)<.05); print("E(X1|min~3.3,max~5.5)=%.3f vs 4.4"%x[i,0].mean()); assert abs(x[i,0].mean()-4.4)<.05
