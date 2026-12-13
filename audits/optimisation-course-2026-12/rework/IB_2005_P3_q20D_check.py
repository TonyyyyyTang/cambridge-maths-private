"""Audit check for IB/2005/P3/q20D (fresh auditor, Claude Opus 5.5)."""
import random
import sympy as sp
import numpy as np
from scipy.optimize import linprog

R = sp.Rational
A = sp.Matrix([[0,1,-11],[-3,2,-7],[9,-2,10]])
b = sp.Matrix([11,16,29]); c = sp.Matrix([4,1,-9])

# full tableau [A | I | b], payoff row [c | 0 | 0]
T = sp.Matrix.hstack(A, sp.eye(3), b)
P = sp.Matrix([[*c, 0,0,0, 0]])
basis = [3,4,5]
def pivot(T,P,r,k):
    T = T.copy(); P = P.copy()
    T[r,:] = T[r,:]/T[r,k]
    for i in range(T.rows):
        if i!=r: T[i,:] -= T[i,k]*T[r,:]
    P[0,:] -= P[0,k]*T[r,:]
    return T,P
T,P = pivot(T,P,2,0); basis[2]=0
print("after first pivot (should match printed tableau):"); sp.pprint(T); sp.pprint(P)
printed = sp.Matrix([[0,1,-11,1,0,0,11],[0,R(4,3),R(-11,3),0,1,R(1,3),R(77,3)],
                     [1,R(-2,9),R(10,9),0,0,R(1,9),R(29,9)]])
assert T == printed and P == sp.Matrix([[0,R(17,9),R(-121,9),0,0,R(-4,9),R(-116,9)]])
step=1
while True:
    k = max(range(6), key=lambda j: P[0,j])
    if P[0,k] <= 0: break
    rows = [i for i in range(3) if T[i,k] > 0]
    r = min(rows, key=lambda i: T[i,6]/T[i,k])
    print(f"pivot {step+1}: enter col {k}, ratios", {i: T[i,6]/T[i,k] for i in rows}, "leave row", r)
    T,P = pivot(T,P,r,k); basis[r]=k; step+=1
    sp.pprint(T); sp.pprint(P)
names = ['x1','x2','x3','z1','z2','z3']
print("final basis:", [names[j] for j in basis])
x = [0]*3
for i,j in enumerate(basis):
    if j<3: x[j]=T[i,6]
print("x* =", x, "value", (c.T*sp.Matrix(x))[0])
y = [-P[0,3+i] for i in range(3)]
print("y* =", y, "dual value", (b.T*sp.Matrix(y))[0])
print("A^T y - c =", list(A.T*sp.Matrix(y)-c))
Binv = A.inv()
print("B^{-1} (rows x1,x2,x3) =", Binv.tolist())
e1,e2,e3 = sp.symbols('e1 e2 e3')
xe = Binv*(b+sp.Matrix([e1,e2,e3]))
for v,ex in zip(names,xe):
    print(f"{v}(eps) =", sp.simplify(ex), ">= 0  <=>", sp.expand(33*ex) , ">= 0 (times 33)")

# (c) randomised check: y* optimal for amended dual iff conditions hold
ys = np.array([1,2/3,2/3])
def cond(e):
    return (2*e[0]+4*e[1]+5*e[2] >= -231 - 1e-9 and -e[0]+3*e[1]+e[2] >= -66 - 1e-9
            and -4*e[0]+3*e[1]+e[2] >= -33 - 1e-9)
random.seed(1)
Anp = np.array(A.tolist(), dtype=float); cnp = np.array(c.T.tolist()[0], dtype=float)
mism = 0; nin = 0
for _ in range(3000):
    e = np.array([random.uniform(-150,150) for _ in range(3)])
    bb = np.array([11,16,29]) + e
    # dual: min bb.y s.t. A^T y >= c, y >= 0
    res = linprog(bb, A_ub=-Anp.T, b_ub=-cnp, bounds=[(0,None)]*3, method='highs')
    yopt = res.status==0 and abs(res.fun - bb@ys) < 1e-7*(1+abs(res.fun))
    nin += cond(e)
    if yopt != cond(e): mism += 1
print(f"random tests: {nin} of 3000 satisfy conditions; mismatches = {mism}")
