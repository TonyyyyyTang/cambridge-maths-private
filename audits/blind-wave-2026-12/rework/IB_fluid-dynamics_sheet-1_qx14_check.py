# Vertical force balance solved numerically, with mass conservation retained, against U^2/2g.
from scipy.optimize import brentq
rho, g, pa, U = 1000., 9.81, 1.013e5, 5.
print("U^2/2g =", U*U/2/g, " with g=10:", U*U/20)
for d0, V in [(1.,0.05),(1.,0.3),(2.,0.1)]:
    # d0: draught at rest, V: speed of oncoming water in barge frame
    def p_bottom(d):                       # Bernoulli from a surface point far ahead (z=0, speed V)
        return pa + .5*rho*V*V - .5*rho*U*U + rho*g*d
    d = brentq(lambda d: p_bottom(d)-pa-rho*g*d0, 0, 50)
    H = d/(1-V/U); gap = H-d               # canal depth for which V*H = U*gap
    assert abs(V*H-U*gap) < 1e-9
    assert abs((d-d0)-(U*U-V*V)/2/g) < 1e-9
    assert abs((d-d0)-U*U/2/g) < 0.01*U*U/2/g
    print(f"d0={d0} V={V}: sinkage={d-d0:.4f} m, canal depth={H:.3f} m, gap={gap:.3f} m")
print("ALL OK")
