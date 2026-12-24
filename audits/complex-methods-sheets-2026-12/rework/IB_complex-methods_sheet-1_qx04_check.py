import sympy as sp
x, y = sp.symbols('x y', real=True)
Z = sp.symbols('Z')
phi = sp.exp(x)*(x*sp.cos(y) - y*sp.sin(y))
psi = sp.exp(x)*(x*sp.sin(y) + y*sp.cos(y))
d, s = sp.diff, sp.simplify
assert s(d(phi, x, 2) + d(phi, y, 2)) == 0
print("phi harmonic: ok")
assert s(d(phi, x) - d(psi, y)) == 0 and s(d(phi, y) + d(psi, x)) == 0
print("Cauchy-Riemann for (phi,psi): ok")
assert s(d(phi, x)*d(psi, x) + d(phi, y)*d(psi, y)) == 0
print("grad phi . grad psi = 0: ok")
z = x + sp.I*y
assert s(sp.expand_complex(z*sp.exp(z)) - phi - sp.I*psi) == 0
print("z e^z = phi + i psi: ok")
g2 = d(phi, x)**2 + d(phi, y)**2
assert s(g2 - sp.exp(2*x)*((x + 1)**2 + y**2)) == 0
print("|grad phi|^2 = e^{2x}((x+1)^2+y^2), zero only at z=-1: ok")
assert phi.subs(y, 0).subs(x, Z) == Z*sp.exp(Z)
print("phi(z,0) = z e^z: ok")
print("series of z e^z about -1:", sp.series(((Z - 1)*sp.exp(Z - 1)), Z, 0, 4), "(Z = z+1)")
# phi = y: phi(z,0) = 0 fails; general formula f' = phi_x(z,0) - i phi_y(z,0)
def fprime(p): return s((d(p, x) - sp.I*d(p, y)).subs(y, 0).subs(x, Z))
print("phi=y: phi(z,0) =", sp.Integer(0), ", f' =", fprime(y), "-> f = -iz")
assert s(fprime(phi) - (Z + 1)*sp.exp(Z)) == 0
print("general formula gives f' = (z+1)e^z here: ok")
