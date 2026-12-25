import sympy as sp, itertools
p=sp.symbols('p')
def Ex(h):  # enumerate the sample space of (X1,X2)
    return sp.expand(sum(h(a,b)*p**(a+b)*(1-p)**(2-a-b) for a,b in itertools.product((0,1),repeat=2)))
assert sp.expand(Ex(lambda a,b:2008-sp.Rational(a+b,2))-(2008-p))==0
assert sp.expand(Ex(lambda a,b:int(a+b==0))-(1-p)**2)==0
assert sp.expand(Ex(lambda a,b:(-2)**(a+b))-(1-3*p)**2)==0
print("(a),(b),(c) unbiased: ok")
c=sp.symbols('c00 c01 c10 c11'); e=Ex(lambda a,b:c[2*a+b])
eqs=sp.Poly(sp.expand(e*(1-p/2)-1),p).coeffs()
sol=sp.solve(eqs,c,dict=True); print("(d) coefficient equations:",eqs," solutions:",sol); assert sol==[]
print("(c) theta at p=1/3:",((1-3*p)**2).subs(p,sp.Rational(1,3)))
print("ALL PASS")
