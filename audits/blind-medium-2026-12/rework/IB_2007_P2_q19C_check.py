"""Size, power and optimality of the test |x| > -log(alpha)."""
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
from scipy.optimize import linprog
f=lambda x,th:.5*abs(x)**(th-1)*np.exp(-abs(x))/gamma(th)
for th in (1,1.5,2,4): assert abs(2*quad(f,0,np.inf,args=(th,))[0]-1)<1e-7
for a in (.01,.05,.3,.9):
    c=-np.log(a); s=2*quad(f,c,np.inf,args=(1,))[0]; p=2*quad(f,c,np.inf,args=(2,))[0]
    print(f"alpha={a}: size {s:.8f} power {p:.8f} alpha(1-log alpha) {a*(1-np.log(a)):.8f}")
    assert abs(s-a)<1e-8 and abs(p-a*(1-np.log(a)))<1e-8
# independent optimality test: best (randomised) test on a grid by linear programming, no threshold form assumed
g=np.linspace(-20,20,1201); h=g[1]-g[0]; a=.1
for th in (1.2,2,3.5):
    w0=f(g,1)*h; w1=f(g,th)*h
    r=linprog(-w1,A_ub=[w0],b_ub=[a],bounds=(0,1)); best=-r.fun
    p=2*quad(f,-np.log(a),np.inf,args=(th,))[0]
    print(f"theta={th}: LP best power {best:.5f}, threshold test {p:.5f}"); assert abs(best-p)<6e-3
print("ALL OK")
