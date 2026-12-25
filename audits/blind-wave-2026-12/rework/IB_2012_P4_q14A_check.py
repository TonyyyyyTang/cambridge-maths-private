import sympy as sp, mpmath as mp
x, y = sp.symbols('x y', real=True)
ph = (sp.atan((1-x)/y)+sp.atan((1+x)/y))/sp.pi
assert sp.simplify(sp.diff(ph, x, 2)+sp.diff(ph, y, 2)) == 0
print("harmonic: OK")
f = lambda a, b: (mp.atan((1-a)/b)+mp.atan((1+a)/b))/mp.pi
for a, b in [(0, 1), (.4, .3), (2.5, .7), (-1, .5), (-3, 2)]:
    # transform of data 2 sin k/k, damped by e^{-|k|y}, inverted numerically
    F = mp.quad(lambda k: 2*mp.sinc(k)*mp.exp(-k*b)*mp.cos(k*a), mp.linspace(0, 45/b, 60))/mp.pi
    I = b/mp.pi*mp.quad(lambda t: 1/(b*b+(a-t)**2), [-1, max(-1, min(1, a)), 1])
    print((a, b), mp.nstr(F, 12), mp.nstr(I, 12), mp.nstr(f(a, b), 12))
    assert abs(F-f(a, b)) < 1e-10 and abs(I-f(a, b)) < 1e-10
print("y->0+: x=0.5,0.999,1,1.001,3 ->", [mp.nstr(f(a, 1e-9), 6) for a in (.5, .999, 1, 1.001, 3)])
print("y=1e6, x=0,50:", mp.nstr(f(0, 1e6), 5), mp.nstr(f(50, 1e6), 5), " OK")
