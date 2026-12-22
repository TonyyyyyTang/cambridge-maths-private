"""Uniform[0,theta] observation, Gamma(2,1) prior: posterior and Bayes estimate."""
import sympy as sp
th, x, c = sp.symbols('theta x c', positive=True)
a = sp.symbols('a', real=True)
u = sp.symbols('u', positive=True)

def over_tail(g):
    """Integral of g(theta) over theta in (x, oo), by theta = x + u."""
    return sp.simplify(sp.integrate(sp.expand(sp.simplify(g.subs(th, x + u))), (u, 0, sp.oo)))

prior = th*sp.exp(-th)
assert sp.integrate(prior, (th, 0, sp.oo)) == 1
joint = sp.simplify(prior/th)                 # on 0 <= x <= theta
marg = over_tail(joint)
assert sp.simplify(marg - sp.exp(-x)) == 0    # marginal of X is Exp(1)
post = sp.simplify(joint/marg)
assert sp.simplify(post - sp.exp(x - th)) == 0
assert over_tail(post) == 1
mean = over_tail(th*post)
assert sp.simplify(mean - (x + 1)) == 0
risk = over_tail(c*(th - a)**2*post)
assert sp.simplify(risk - c*(1 + (a - x - 1)**2)) == 0
assert sp.solve(sp.diff(risk, a), a) == [x + 1]
assert sp.simplify(risk.subs(a, x + 1) - c) == 0
assert sp.diff(risk, a, 2) == 2*c
print("PASS posterior exp(-(theta-x)) on theta>x; Bayes estimate x+1; minimum expected loss c")
