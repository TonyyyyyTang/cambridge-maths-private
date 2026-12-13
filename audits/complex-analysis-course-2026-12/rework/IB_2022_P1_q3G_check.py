# Blind audit check for IB/2022/P1/q3G (Claude Opus 5.5 fresh auditor)
import sympy as sp
z = sp.symbols('z')
f = z/sp.sin(z)
# removable singularity: limit at 0 and Laurent series has no negative powers
print("limit z->0 of z/sin z:", sp.limit(f, z, 0))
ser = sp.series(f, z, 0, 14).removeO()
print("series:", sp.expand(ser))
# Taylor coefficients a_{2n}; ratio test estimate of radius: |a_{2n}/a_{2n+2}|^(1/2) -> pi
N = 40
coeffs = sp.Poly(sp.series(f, z, 0, 2*N+2).removeO(), z).all_coeffs()[::-1]
a = [coeffs[2*n] for n in range(N+1)]
for n in (5, 10, 20, 39):
    r = sp.sqrt(a[n]/a[n+1])
    print(f"sqrt(a_{2*n}/a_{2*n+2}) =", sp.N(r, 15))
print("pi =", sp.N(sp.pi, 15))
# Residue at z = pi (simple pole), nonzero
print("residue at pi:", sp.residue(f, z, sp.pi))
# zeros of sin are real multiples of pi: sin(x+iy)=sin x cosh y + i cos x sinh y
x, y = sp.symbols('x y', real=True)
print("sin(x+iy) expanded:", sp.expand_complex(sp.sin(x+sp.I*y)))
