"""Check the integral formula for h and its derivatives on non-trivial functions f."""
import sympy as sp, mpmath as mp
x,y,t = sp.symbols('x y t', real=True)
for f in (sp.exp(x*y)+x**2*sp.sin(y+x), sp.cos(x-2*y)*y+sp.exp(-y), x**3*y**4-2*y**2*x+y**5):
    R = (f - f.subs(y,0) - y*sp.diff(f,y).subs(y,0))/y**2      # what h must be when y != 0
    F2 = sp.diff(f,y,2)
    for (i,j) in ((0,0),(1,0),(0,1),(1,2)):
        integrand = sp.lambdify((t,x,y), (1-t)*t**j*sp.diff(F2,x,i,y,j).subs(y,t*y), 'mpmath')
        lhs = sp.lambdify((x,y), sp.diff(R,x,i,y,j), 'mpmath')
        for a,b in ((0.7,1.3),(-1.1,-0.6)):
            assert abs(lhs(a,b)-mp.quad(lambda s: integrand(s,a,b),[0,1])) < 1e-9
        # value on the axis y=0 is the limit of the quotient's derivative
        if (i,j)==(0,0):
            s = sp.limit(R.subs(x,sp.Rational(1,3)), y, 0)
            assert abs(sp.N(s)-mp.quad(lambda s: integrand(s,mp.mpf(1)/3,0),[0,1])) < 1e-9
print("h and derivatives D1^i D2^j h = int (1-t)t^j D1^i D2^(j+2) f(x1,t x2) dt: ok")
