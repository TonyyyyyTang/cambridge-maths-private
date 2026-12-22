"""Blind audit check, IB 2023 P1 15D."""
import sympy as sp, math
x, y, z, t = sp.symbols('x y z t', real=True)
X = (x, y, z)
def curl(F): return sp.Matrix([sp.diff(F[2],y)-sp.diff(F[1],z), sp.diff(F[0],z)-sp.diff(F[2],x), sp.diff(F[1],x)-sp.diff(F[0],y)])
def div(F): return sum(sp.diff(F[i], X[i]) for i in range(3))
def lap(F): return sp.Matrix([sum(sp.diff(c, v, 2) for v in X) for c in F])
E = sp.Matrix([sp.Function(f'E{i}')(x,y,z,t) for i in range(3)])
B = sp.Matrix([sp.Function(f'B{i}')(x,y,z,t) for i in range(3)])
e0, m0 = sp.symbols('epsilon0 mu0', positive=True)
zero = lambda M: sp.simplify(M) == sp.zeros(3,1)
# (a) rho := e0 div E, J := curl B/m0 - e0 E_t satisfy continuity identically
J = curl(B)/m0 - e0*sp.diff(E, t)
assert sp.simplify((sp.diff(e0*div(E), t) + div(J)).doit()) == 0
# (b),(c) identities
grad = lambda f: sp.Matrix([sp.diff(f, v) for v in X])
assert zero((curl(curl(E)) - grad(div(E)) + lap(E)).doit())
assert sp.simplify((div(E.cross(B)) - B.dot(curl(E)) + E.dot(curl(B))).doit()) == 0
# (c) u_t + div S + J.E = 0, modulo Faraday B_t = -curl E
ut = e0*E.dot(sp.diff(E,t)) + B.dot(-curl(E))/m0
assert sp.simplify((ut + div(E.cross(B))/m0 + J.dot(E)).doit()) == 0
# (d) general transverse wave: k=(1,2,2)q, E0 perpendicular to k
q, A, C = sp.symbols('q A C', positive=True)
k = q*sp.Matrix([1,2,2]); E0 = A*sp.Matrix([2,1,-2]) + C*sp.Matrix([2,-2,1])
c = 1/sp.sqrt(e0*m0); w = c*3*q
assert sp.expand(k.dot(E0)) == 0 and sp.simplify(k.norm() - 3*q) == 0
ph = k.dot(sp.Matrix(X)) - w*t
Ew = E0*sp.sin(ph); Bw = k.cross(E0)/w*sp.sin(ph)
assert sp.simplify(div(Ew)) == 0 and sp.simplify(div(Bw)) == 0
assert zero(curl(Ew)+sp.diff(Bw,t)) and zero(curl(Bw)-sp.diff(Ew,t)/c**2)
S = Ew.cross(Bw)/m0; kh = k/(3*q); E2 = E0.dot(E0)
assert zero(S - e0*c*E2*sp.sin(ph)**2*kh)
u = e0*Ew.dot(Ew)/2 + Bw.dot(Bw)/(2*m0)
assert zero(S - c*u*kh)
s = sp.symbols('s', real=True); av = sp.integrate(sp.sin(s)**2, (s,0,2*sp.pi))/(2*sp.pi)
assert av == sp.Rational(1,2)
assert sp.simplify(e0*Ew.dot(Ew)/2 - Bw.dot(Bw)/(2*m0)) == 0
# (b),(e) numbers with the data of the question
eps, mu = 8.85e-12, 1.25e-6
cc = 1/math.sqrt(eps*mu); Sav = 1/(4*math.pi*0.1**2); Eamp = math.sqrt(2*Sav/(eps*cc))
assert abs(cc-3.0066e8) < 1e4 and abs(Sav-7.958) < 1e-3 and abs(Eamp-77.34) < 0.05
print(f"c={cc:.5e} m/s, <S>={Sav:.4f} W/m^2, E0={Eamp:.3f} V/m (rms {Eamp/2**.5:.2f})")
print("PASS: continuity, wave-equation and Poynting identities; plane wave S=eps0 c E0^2 sin^2 k-hat = c u k-hat; numbers")
