"""Blind audit check, IB/2004/P1/q3G: hyperbolic area of 0<x<1, y>1."""
import sympy as sp
x, y, t = sp.symbols('x y t', positive=True)
Y = sp.symbols('Y', positive=True)
E, F, G = 1/y**2, 0, 1/y**2
dens = sp.simplify(sp.sqrt(E*G - F**2))
assert dens == 1/y**2
part = sp.simplify(sp.integrate(dens, (y, 1, Y), (x, 0, 1)))
area = sp.integrate(dens, (y, 1, sp.oo), (x, 0, 1))
assert sp.simplify(part - (1 - 1/Y)) == 0 and area == 1 and sp.limit(part, Y, sp.oo) == 1
print("density", dens, "| area up to height Y:", part, "| area:", area)
# Independent: image under the isometry z -> -1/z, integrated in the new coordinates.
# y>1 becomes the disc |w-i/2|<1/2, and 0<x<1 becomes Re w<0, |w+1/2|>1/2.
from scipy.integrate import dblquad
import math
# polar at 0: w = r e^{i th}, th in (pi/2, pi); -cos th < r < sin th, needs -cos th < sin th.
v, err = dblquad(lambda r, th: r/(r*math.sin(th))**2, math.pi/2, 3*math.pi/4,
                 lambda th: -math.cos(th), lambda th: math.sin(th))
print("area of image under z->-1/z by quadrature:", v)
assert abs(v - 1) < 1e-6
# length formula: vertical segment from i to i*e has length 1; horizontal segment i to 1+i has length 1
assert sp.integrate(1/t, (t, 1, sp.E)) == 1
print("ALL PASS")
