import sympy as sp, numpy as np
w, n, th, L, t = sp.symbols('w n theta L t', positive=True)
EW, EW2 = [sp.simplify(sp.integrate(n*w**(n-1+k), (w, 0, 1))) for k in (1, 2)]
assert sp.simplify(EW-n/(n+1)) == 0 and sp.simplify(EW2-n/(n+2)) == 0
assert sp.simplify(th**2*(EW2-2*EW+1)-2*th**2/((n+1)*(n+2))) == 0
u = sp.symbols('u', positive=True)
mean = sp.integrate(u/(2*th), (u, 0, 2*th)); var = sp.integrate((u-mean)**2/(2*th), (u, 0, 2*th))
assert sp.simplify(mean-th) == 0 and sp.simplify(var/n-th**2/(3*n)) == 0
# interval [That, n That/(n-L)): expected length
assert sp.simplify(th*EW*(n/(n-L)-1)-(n*th/(n+1))*(L/(n-L))) == 0
assert sp.limit((1-t/n)**n, n, sp.oo) == sp.exp(-t)
# MLE by grid
rng = np.random.default_rng(2)
for _ in range(50):
    x = rng.uniform(0, 3, 5); g = np.linspace(0.01, 5, 100001)
    lik = np.where(x.max() <= 2*g, (2*g)**-5.0, 0)
    assert abs(g[lik.argmax()]-x.max()/2) < 1e-4
# coverage 1-(1-L/n)^n >= 1-alpha, tends to 1-alpha; Monte Carlo
for al in (0.01, 0.05, 0.3):
    l = np.log(1/al)
    for N in (5, 20, 200):
        c = 1-(1-l/N)**N
        assert c >= 1-al
        TH = 1.7; That = TH*rng.random((400000//N, N)).max(1)
        mc = ((That <= TH) & (TH < N*That/(N-l))).mean()
        assert abs(mc-c) < 5*np.sqrt(c*(1-c)*N/400000)+1e-3
    assert abs(1-(1-l/1e6)**1e6-(1-al)) < 1e-4
# sample mean not sufficient (n=2,3): P(max>2 , Xbar<2) is 0 at theta=1, positive at theta=2
for N in (2, 3):
    y = rng.random((200000, N))
    f = lambda T: ((2*T*y).max(1) > 2) & ((2*T*y).mean(1) < 2)
    assert f(1).mean() == 0 and f(2).mean() > 0.05
print('PASS MLE, MSEs, limit h, interval length and coverage, non-sufficiency of the mean for n>=2')
