import sympy as sp, numpy as np
k,n,t=sp.symbols('k n theta',positive=True)
# exact check with a real distribution: X=0 or 2theta w.p. 1/2 (mean theta, variance theta^2), Xbar=2theta B/N, B~Bin(N,1/2)
for N in (1,2,3,6):
    pm=[sp.binomial(N,b)/sp.Integer(2)**N for b in range(N+1)]
    mse=sp.expand(sum(p*(k*2*t*b/N-t)**2 for b,p in enumerate(pm)))
    assert sp.simplify(mse-t**2*(k**2/N+(k-1)**2))==0
    r=sorted(sp.solve(sp.Eq(mse,t**2/N),sp.Symbol('k',positive=True))); lo=sp.Rational(N-1,N+1)
    f=sp.lambdify(k,mse.subs(t,1)-sp.Rational(1,N))
    for K in np.linspace(-.5,2,2501):
        if min(abs(K-float(lo)),abs(K-1))>1e-6: assert (f(K)<0)==(float(lo)<K<1)
    print("n =",N,"MSE =",sp.factor(mse),"; interval (",lo,", 1 )")
rng=np.random.default_rng(0); N=4; X=rng.exponential(3,(10**6,N)).mean(1)   # Exp mean 3: mean 3, var 9
for K in (.5,.6,.8,1,1.1): print(K, ((K*X-3)**2).mean(), 9*(K**2/N+(K-1)**2), "threshold",9/N)
