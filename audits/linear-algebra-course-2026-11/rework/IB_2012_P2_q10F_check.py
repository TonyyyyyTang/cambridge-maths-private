from sympy import Matrix, symbols, integrate, simplify, eye, Rational, exp, sin, pi, solve
# (i) adjoint matrix G^-1 A^T H for general Gram matrices, and the duality square
G = Matrix([[2,1],[1,3]])
H = Matrix([[2,0,1],[0,1,0],[1,0,4]])
A = Matrix([[1,2],[-1,0],[3,5]])
assert G.is_positive_definite and H.is_positive_definite
B = G.inv()*A.T*H
v = Matrix(symbols('v1:3')); w = Matrix(symbols('w1:4'))
assert simplify(((A*v).T*H*w - v.T*G*(B*w))[0]) == 0
assert G*B == A.T*H            # phi_V T^adj = T^dual phi_W in coordinates
assert B != A.T                # fails for these non-orthonormal bases
# orthonormality is not necessary for one particular T: T = identity, G = H
assert G.inv()*eye(2).T*G == eye(2)
# A^T H = G A^T for ALL A forces G = H = lambda I (2-dim V, 3-dim W)
g = symbols('g11 g12 g22'); h = symbols('h11 h12 h13 h22 h23 h33')
Gs = Matrix([[g[0],g[1]],[g[1],g[2]]])
Hs = Matrix([[h[0],h[1],h[2]],[h[1],h[3],h[4]],[h[2],h[4],h[5]]])
eqs = []
for i in range(2):
    for j in range(3):
        E = Matrix(2,3,lambda a,b: 1 if (a,b)==(i,j) else 0)
        eqs += list(E*Hs - Gs*E)
s = solve(eqs, list(g)+list(h), dict=True)[0]
Gs, Hs = Gs.subs(s), Hs.subs(s)
assert Gs == Gs[0,0]*eye(2) and Hs == Gs[0,0]*eye(3)
# (ii)
t, u = symbols('t u', real=True)
T  = lambda f: integrate(f.subs(t,u), (u,0,t))
Ts = lambda f: integrate(f.subs(t,u), (u,t,1))
fs = [t**0*1+0*t, t, t**3-2*t, exp(t), sin(pi*t)]
from sympy import sympify
fs = [sympify(f) for f in fs]
for f in fs:
    for q in fs:
        assert simplify(integrate((T(f)*q).expand(),(t,0,1)) - integrate((f*Ts(q)).expand(),(t,0,1))) == 0
assert Ts(fs[0]) == 1-t and T(fs[0]) == t
print("PASS: adjoint matrix formula, duality square, scalar Gram condition, Volterra adjoint")
