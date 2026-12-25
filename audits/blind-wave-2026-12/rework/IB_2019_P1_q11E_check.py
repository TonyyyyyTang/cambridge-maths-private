"""Compare claimed Df(C)h = -C^-1 h C^-1 with exact symbolic derivative and with a remainder-order test."""
import sympy as sp, numpy as np
t = sp.symbols('t')
C = sp.Matrix([[2,1,0],[-1,3,1],[4,0,1]]); h = sp.Matrix([[1,-2,5],[0,3,1],[2,2,-7]])
D = (C+t*h).inv().diff(t).subs(t,0)
assert sp.simplify(D + C.inv()*h*C.inv()) == sp.zeros(3)
print("exact directional derivative at C: ok")
rng = np.random.default_rng(0)
for n in (2,4,6):
    A = rng.normal(size=(n,n))+3*np.eye(n); H = rng.normal(size=(n,n)); Ai = np.linalg.inv(A)
    r = [np.linalg.norm(np.linalg.inv(A+e*H)-Ai+e*Ai@H@Ai,2)/(e*np.linalg.norm(H,2)) for e in (1e-2,1e-3,1e-4)]
    print(n, ["%.2e"%x for x in r]); assert r[1] < r[0]/5 and r[2] < r[1]/5
    K = 0.4*H/np.linalg.norm(H,2); I = np.eye(n)
    assert np.linalg.norm(np.linalg.inv(I+K)-I+K,2) <= 0.16/0.6+1e-12   # bound |h|^2/(1-|h|)
    assert np.allclose(np.linalg.inv(A@(I+K))@A, np.linalg.inv(I+K))     # r_C f l_C = f
print("remainder/|h| -> 0, remainder bound and conjugation identity: ok")
