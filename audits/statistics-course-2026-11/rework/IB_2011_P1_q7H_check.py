"""MLE (including X=0,n), beta posterior and quadratic-loss Bayes estimate."""
import sympy as sp, numpy as np
from scipy import stats, integrate, optimize

p, a = sp.symbols('p a', positive=True)
for n in range(1, 7):
    for X in range(n+1):
        L = p**X*(1-p)**(n-X)
        ph = sp.Rational(X, n)
        if 0 < X < n:
            assert sp.simplify(sp.diff(sp.log(L), p).subs(p, ph)) == 0
        Lh = L.subs(p, ph) if 0 < X < n else sp.Integer(1)   # 0**0 = 1 at the ends
        grid = np.linspace(0, 1, 2001)
        vals = grid**X*(1-grid)**(n-X)
        assert vals.max() <= float(Lh) + 1e-12 and abs(grid[vals.argmax()] - float(ph)) <= 1/2000
        # exact Bayes calculation with integer prior parameters
        for M in (1, 2, 5):
            for N in (1, 3):
                prior = sp.gamma(M+N)/(sp.gamma(M)*sp.gamma(N))*p**(M-1)*(1-p)**(N-1)
                joint = sp.expand(sp.binomial(n, X)*L*prior)
                m = sp.integrate(joint, (p, 0, 1))
                post = sp.gamma(M+N+n)/(sp.gamma(M+X)*sp.gamma(N+n-X))*p**(M+X-1)*(1-p)**(N+n-X-1)
                assert sp.expand(joint/m - post) == 0
                risk = sp.expand(sp.integrate(sp.expand((p-a)**2*post), (p, 0, 1)))
                sol = sp.solve(sp.diff(risk, a), a)
                assert sol == [sp.Rational(M+X, M+N+n)] and sp.diff(risk, a, 2) == 2
# non-integer prior, extreme data, numerically
for M, N, n, X in [(0.5, 0.5, 10, 0), (0.5, 0.5, 10, 10), (2.3, 0.7, 9, 4)]:
    post = stats.beta(M+X, N+n-X)
    f = lambda t: post.var() + (post.mean()-t)**2
    est = (M+X)/(M+N+n)
    assert abs(post.mean()-est) < 1e-12
    q = integrate.quad(lambda u: u**(M+X-1)*(1-u)**(N+n-X-1), 0, 1)[0]
    q1 = integrate.quad(lambda u: u**(M+X)*(1-u)**(N+n-X-1), 0, 1)[0]
    assert abs(q1/q - est) < 1e-6
    w = n/(M+N+n); assert abs(w*X/n + (1-w)*M/(M+N) - est) < 1e-12
print("PASS: MLE X/n, posterior Beta(M+X,N+n-X), Bayes estimate (M+X)/(M+N+n) verified")
