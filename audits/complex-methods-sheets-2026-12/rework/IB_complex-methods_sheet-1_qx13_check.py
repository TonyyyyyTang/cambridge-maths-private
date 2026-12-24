"""Blind-audit check of my own maps f1, f2, g1, g2: containment, onto (explicit inverse), one-to-one."""
import cmath, math, random
import numpy as np
random.seed(13)
pi = math.pi
f1 = lambda z: (((1+z)/(1-z))**4 + 1j)/(((1+z)/(1-z))**4 - 1j)
f2 = lambda z: (1+cmath.sinh(pi*z/2))/(1-cmath.sinh(pi*z/2))
g1 = lambda z: ((1+z)/(1-z))**2
U1 = lambda z: abs(z) < 1 and abs(z+1j) > math.sqrt(2)
U2 = lambda z: z.real < 0 and abs(z.imag) < 1

def f1inv(w):
    s = 1j*(w+1)/(w-1)                       # lower half-plane
    assert s.imag < 0
    t = cmath.phase(s) % (2*pi)              # in (pi, 2pi)
    Z = abs(s)**.25*cmath.exp(1j*t/4)
    return (Z-1)/(Z+1)
def f2inv(w):
    s = (w-1)/(w+1); assert s.real < 0
    r = np.roots([1, -2*s, -1]); e = min(r, key=abs)
    return cmath.log(complex(e))*2/pi
def g1inv(w):
    r = cmath.sqrt(w); return (r-1)/(r+1)
def disc():
    return math.sqrt(random.random())*.999*cmath.exp(2j*pi*random.random())

n = 0
while n < 5000:
    z = complex(random.uniform(-1, 1), random.uniform(-1, 1))
    if U1(z) and abs(1-z) > 1e-2 and abs(1+z) > 1e-2:
        n += 1; w = f1(z); assert abs(w) < 1 and abs(f1inv(w)-z) < 1e-6
for _ in range(5000):
    z = complex(-random.expovariate(1)-1e-3, random.uniform(-.999, .999))
    if z.real > -6:
        w = f2(z); assert abs(w) < 1 and abs(f2inv(w)-z) < 1e-5, z
    w = disc()
    z = f1inv(w); assert U1(z) and abs(f1(z)-w) < 1e-6
    z = f2inv(w); assert U2(z) and abs(f2(z)-w) < 1e-6
    z = disc(); w = g1(z)
    assert not (w.imag == 0 and w.real <= 0) and abs(g1inv(w)-z) < 1e-8
    c = complex(random.gauss(0, 3), random.gauss(0, 3))
    assert abs(g1inv(c)) < 1 and abs(g1(g1inv(c))-c) < 1e-6*(1+abs(c))
    a = random.uniform(.05, 2*pi); t = random.uniform(1e-4, 1-1e-4)*a; r = random.expovariate(1)+1e-6
    w = complex(math.log(r), t)/a
    assert 0 < w.imag < 1 and abs(cmath.exp(a*w)-r*cmath.exp(1j*t)) < 1e-9*(1+r)
# corner angle of U1 at z=1, and boundary images on the unit circle
t = math.sqrt(2)-1
print("arg of (1+z)/(1-z) at z=i(sqrt2-1), in units of pi:", cmath.phase((1+1j*t)/(1-1j*t))/pi)
for th in (.3, 1.2, 2.5):
    assert abs(abs(f1(cmath.exp(1j*th)))-1) < 1e-9
for th in (1.1, 1.6, 2.0):
    assert abs(abs(f1(-1j+math.sqrt(2)*cmath.exp(1j*th)))-1) < 1e-9
for z in (-.7+1j, -.7-1j, .4j, -.9j):
    assert abs(abs(f2(z))-1) < 1e-9
print("f1, f2, g1, g2: containment, inverse and boundary checks ok")
