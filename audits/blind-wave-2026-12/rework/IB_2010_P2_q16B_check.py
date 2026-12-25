import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
x,y=sp.symbols('x y',positive=True); al=sp.symbols('alpha',real=True)
u=(x**2+y**2)*sp.exp((al-2)*sp.atan2(y,x))
assert sp.simplify(((x-y)*u.diff(x)+(x+y)*u.diff(y)-al*u)/u)==0
assert sp.simplify(u.subs(y,0)-x**2)==0
# integrate characteristics numerically through theta=pi and 2 pi
for a in (-1.,0.5,2.,3.):
    f=lambda s,v:[v[0]-v[1],v[0]+v[1],a*v[2]]
    s=solve_ivp(f,(0,2*np.pi),[1.,0,1.],t_eval=[1.3,np.pi,2*np.pi],rtol=1e-11,atol=1e-12).y
    X,Y,U=s
    assert np.isclose(U[0],(X[0]**2+Y[0]**2)*np.exp((a-2)*np.arctan2(Y[0],X[0])),rtol=1e-7)
    assert np.isclose(X[1],-np.exp(np.pi)) and abs(Y[1])<1e-6 and np.isclose(U[1],X[1]**2*np.exp((a-2)*np.pi),rtol=1e-6)
    assert np.isclose(X[2],np.exp(2*np.pi)) and abs(Y[2])<1e-4
    print('alpha',a,'u/x^2 after half turn',U[1]/X[1]**2,'after full turn',U[2]/X[2]**2,'predicted',np.exp(2*np.pi*(a-2)))
print('ALL OK')
