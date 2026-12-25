import sympy as sp
r,th,A=sp.symbols('r theta A',positive=True)
P2=(3*sp.cos(th)**2-1)/2
i=-2*A/3+2*A/15*r**2*P2; o=-2*A/(3*r)+2*A/15*P2/r**3
lap=lambda f:sp.simplify(sp.diff(r**2*f.diff(r),r)+sp.diff(sp.sin(th)*f.diff(th),th)/sp.sin(th))
print('Laplacians',lap(i),lap(o)); print('continuity',sp.simplify((i-o).subs(r,1)))
print('jump - A sin^2',sp.simplify((o.diff(r)-i.diff(r)).subs(r,1)-A*sp.sin(th)**2)); print('limit',sp.limit(o,r,sp.oo))
