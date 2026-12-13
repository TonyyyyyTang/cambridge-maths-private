"""Blind audit check for IB/2025/P4/q3E (Claude Opus 5.5 fresh auditor).
Algebraic identities used in the proof, plus a numerical sanity check."""
import sympy as sp
import numpy as np
u, v, ux, uy = sp.symbols('u v u_x u_y', real=True)
# Re((1+i)(u+iv)) = u - v
print("Re((1+i)(u+iv)) =", sp.expand(sp.re((1+sp.I)*(u+sp.I*v))))
# |f|^2 = c^2 constant + Cauchy-Riemann: linear system for (u_x, u_y) has determinant u^2+v^2
M = sp.Matrix([[u, -v], [v, u]])
print("det of system [[u,-v],[v,u]] =", sp.factor(M.det()))
# Mean value property sanity check for a sample holomorphic function
g = lambda w: np.exp((1+1j)*np.sin(w)) + w**3
a, r = 0.2+0.1j, 0.5
th = np.linspace(0, 2*np.pi, 20001)[:-1]
print("MVP error:", abs(np.mean(g(a + r*np.exp(1j*th))) - g(a)))
# Non-constant example violating hypothesis, to see the hypothesis matters: f(z)=z/2 has Re f > Im f somewhere
zs = np.array([0.5, -0.5j])
print("f=z/2: Re f - Im f at 0.5 and -0.5i:", (zs/2).real - (zs/2).imag)
