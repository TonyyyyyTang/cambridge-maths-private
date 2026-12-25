import numpy as np, sympy as sp
x=sp.symbols('x')
for n,m in [(1,2),(3,5),(4,8),(7,11)]:
    F=1-sp.sin(2*n)/(4*sp.Integer(n))-sp.sin(2*m)/(4*sp.Integer(m))-sp.sin(sp.Integer(n-m))/(n-m)+sp.sin(sp.Integer(n+m))/(n+m)
    I=sp.Integral((sp.sin(n*x)-sp.sin(m*x))**2,(x,0,1)).evalf(20)
    assert abs(sp.N(F,20)-I)<1e-14
N=400000; t=(np.arange(N)+.5)/N
def d(n,m): return np.mean(abs(np.sin(n*t)-np.sin(m*t)))
mn=min(d(n,2*n) for n in range(4,400))
assert mn>=.25
big=d(3000,6000); assert abs(big-5/(2*np.pi))<2e-3
# homogeneity / triangle inequality spot check
rng=np.random.default_rng(0)
for _ in range(50):
    f=np.polyval(rng.normal(size=5),t); g=np.polyval(rng.normal(size=5),t)
    assert np.mean(abs(f+g))<=np.mean(abs(f))+np.mean(abs(g))+1e-12
print(f"PASS: L2 formula; min_(4<=n<400) ||f_n-f_2n|| = {mn:.4f} >= 1/4; ||f_3000-f_6000|| = {big:.4f}, 5/(2pi) = {5/(2*np.pi):.4f}")
