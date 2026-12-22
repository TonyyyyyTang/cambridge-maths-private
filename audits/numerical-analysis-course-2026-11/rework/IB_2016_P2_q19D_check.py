import sympy as sp
R_ = sp.Rational
A = sp.Matrix([[3,1,1],[0,4,1],[0,3,2],[0,0,R_(3,4)]]); b = sp.Matrix([R_(98,25),25,25,0])
def G(m, p, q, c, s):
    O = sp.eye(m); O[p-1,p-1] = O[q-1,q-1] = c; O[p-1,q-1] = s; O[q-1,p-1] = -s; return O
th = sp.Symbol("t", real=True)
for p, q in ((1,2),(1,4),(2,3)):
    O = G(4, p, q, sp.cos(th), sp.sin(th)); assert sp.simplify(O.T*O) == sp.eye(4)
O1 = G(4,2,3,R_(4,5),R_(3,5)); O2 = G(4,3,4,R_(4,5),R_(3,5))
assert O1*A == sp.Matrix([[3,1,1],[0,5,2],[0,0,1],[0,0,R_(3,4)]])
R = O2*O1*A; Q = (O2*O1).T
assert R == sp.Matrix([[3,1,1],[0,5,2],[0,0,R_(5,4)],[0,0,0]])
assert Q == sp.Matrix([[25,0,0,0],[0,20,-12,9],[0,15,16,-12],[0,0,15,20]])/25
assert Q.T*Q == sp.eye(4) and Q*R == A
assert Q.T*b == sp.Matrix([R_(98,25),35,4,-3])
xs = sp.Matrix([-R_(5,3), R_(143,25), R_(16,5)])
assert R[:3,:]*xs == (Q.T*b)[:3,:]
assert (A.T*A).LUsolve(A.T*b) == xs                      # independent: normal equations
res = A*xs - b
assert res == sp.Matrix([0,R_(27,25),-R_(36,25),R_(12,5)]) and A.T*res == sp.zeros(3,1) and res.norm() == 3
print("PASS QR verified exactly; x*=(-5/3,143/25,16/5); minimum residual norm 3")
