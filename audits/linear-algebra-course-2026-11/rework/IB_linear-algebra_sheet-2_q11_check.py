from sympy import symbols, diff, Poly, expand
t = symbols('t'); N = 40
a = symbols('a0:%d' % (2*N+2))
def xi(p, seq):                       # linear form with xi(t^n) = seq[n]
    return sum(c*seq[m[0]] for m,c in Poly(p,t).terms()) if p != 0 else 0
D = lambda p: diff(p,t)
S = lambda p: expand(p.subs(t,t**2)) if hasattr(p,'subs') else p
from sympy import sympify
Ds = lambda s: [n*s[n-1] if n else 0 for n in range(len(s))]
Ss = lambda s: [s[2*n] for n in range((len(s)+1)//2)]
for n in range(N):
    p = sympify(t**n)
    assert xi(D(p),a) == (n*a[n-1] if n else 0) == Ds(a)[n]
    assert xi(S(p),a) == a[2*n] == Ss(a)[n]
    assert xi(D(S(p)),a) == (2*n*a[2*n-1] if n else 0) == Ss(Ds(a))[n]
    assert xi(S(D(p)),a) == (n*a[2*n-2] if n else 0) == Ds(Ss(a))[n]
assert Ss(Ds(a))[:4] == [0,2*a[1],4*a[3],6*a[5]]
assert Ds(Ss(a))[:4] == [0,a[0],2*a[2],3*a[4]]
print("PASS: D*, S*, (DS)*=S*D*, (SD)*=D*S* on t^n for n < 40")
