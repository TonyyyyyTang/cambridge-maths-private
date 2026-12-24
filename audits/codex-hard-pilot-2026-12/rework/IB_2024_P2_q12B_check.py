from mpmath import mp, quad, exp, pi, inf, log
mp.dps=25
J=lambda k: quad(lambda s: s**k/(exp(s)+exp(-s)),[-60,-20,-5,0,5,20,60])  # x=e^s
print(J(2),pi**3/8); print(J(4),5*pi**5/32)
assert abs(J(2)-pi**3/8)<1e-15 and abs(J(4)-5*pi**5/32)<1e-15
lhs=2*J(4)-6*pi**2*J(2)+pi**4*J(0)
assert abs(lhs-pi**5/16)<1e-15   # contour identity, real part
print("PASS")
