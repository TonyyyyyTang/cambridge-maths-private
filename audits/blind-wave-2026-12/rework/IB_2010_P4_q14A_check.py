from sympy import *
t, s = symbols('t s', positive=True)
op = lambda y: expand(diff(y,t,3)-diff(y,t,2)-2*diff(y,t)+2*y)
L = lambda f: simplify(laplace_transform(f,t,s,noconds=True))
y1 = exp(t)-1
assert simplify(op(y1)+2)==0 and [diff(y1,t,k).subs(t,0) for k in range(3)]==[0,1,1]
Y = Function('Y')
d = dsolve(Y(t).diff(t,3)-Y(t).diff(t,2)-2*Y(t).diff(t)+2*Y(t)+2, Y(t), ics={Y(0):0,Y(t).diff(t).subs(t,0):1,Y(t).diff(t,2).subs(t,0):1})
assert simplify(d.rhs-y1)==0
y2 = (t-2)*exp(t)+t+2
assert simplify(L(y2)-1/(s**2*(s-1)**2))==0
g = 2*t+2-exp(t)
assert simplify(op(y2)-g)==0
print("y2(0),y2'(0),y2''(0) =", [diff(y2,t,k).subs(t,0) for k in range(3)])
assert simplify(L(g)-(s**2-2)/(s**2*(s-1)))==0
# using the printed data (0,1,1) instead, transform of the forcing = L(g) - s
G = simplify((s-1)*(s**2-2)/(s**2*(s-1)**2) - s)
print("printed data would need g~ - L(g) =", simplify(G-L(g)), "; limit of g~ at infinity:", limit(G,s,oo))
print("PASS")
