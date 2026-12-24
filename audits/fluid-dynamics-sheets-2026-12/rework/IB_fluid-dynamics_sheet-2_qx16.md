Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-2/qx16 (Berloff sheet 2, Q5)

## Transcription
Page 1 of the archived PDF rendered at 150 dpi and compared word for word. `transcription: ok`. No conventions are printed at the head of the sheet.

## Solution
Conventions: u = grad(phi); two-dimensional streamfunction u = psi_y, v = -psi_x. C is a non-zero constant (C = 0 is no flow).

A flow u = grad(phi) is automatically irrotational; it is incompressible iff div u = lap(phi) = 0. A flow given by psi is automatically incompressible; its vorticity is v_x - u_y = -lap(psi), so it is irrotational iff lap(psi) = 0.

**(1)(a)** phi = C(x^2+y^2): u = 2C(x, y), div u = 4C != 0. Not incompressible, so no streamfunction exists (one would force div u = 0). Streamlines: dx/x = dy/y, so y/x is constant: straight rays from the origin, outward for C > 0, inward for C < 0. Lines of constant phi: circles x^2+y^2 = const, orthogonal to the rays. Origin is a stagnation point.

**(1)(b)** phi = C(x^2-y^2): u = 2C(x, -y), div u = 2C - 2C = 0. Incompressible. psi_y = 2Cx gives psi = 2Cxy + f(x); -psi_x = -2Cy - f'(x) = -2Cy gives f' = 0. So psi = 2Cxy + const. Streamlines: xy = const, rectangular hyperbolae with the axes as asymptotes, the axes themselves (psi = 0) being the streamlines through the stagnation point. For C > 0, flow comes in along the y-axis and goes out along the x-axis. Lines of constant phi: x^2-y^2 = const, rectangular hyperbolae with asymptotes y = +-x, orthogonal to the streamlines.

**(2)(a)** psi = C(x^2+y^2): u = 2C(y, -x), vorticity -lap(psi) = -4C != 0. Not irrotational, so no velocity potential (curl grad = 0). Rigid rotation with angular velocity -2C. Streamlines: circles x^2+y^2 = const, clockwise for C > 0. There are no lines of constant phi.

**(2)(b)** psi = C(x^2-y^2): u = (-2Cy, -2Cx), vorticity -2C + 2C = 0. Irrotational. phi_x = -2Cy gives phi = -2Cxy + g(y); phi_y = -2Cx + g'(y) = -2Cx gives g' = 0. So phi = -2Cxy + const. Streamlines: x^2-y^2 = const with y = +-x through the stagnation point. For C > 0, inflow along y = x (there u = -2C(x, x)), outflow along y = -x (there u = 2C(x, -x)). Lines of constant phi: xy = const.

(2)(b) is (1)(b) rotated through 45 degrees: both are stagnation-point flows.

**What the sketches must show.** Four streamline diagrams with arrows and the sign of C stated: (1a) rays, with phi circles; (1b) xy = const, with phi curves x^2-y^2 = const; (2a) circles, no phi curves; (2b) x^2-y^2 = const, with phi curves xy = const. Families in 1a, 1b, 2b meet at right angles away from the origin.

## Final answers
(1a) not incompressible, div u = 4C. (1b) incompressible, psi = 2Cxy + const. (2a) not irrotational, vorticity -4C. (2b) irrotational, phi = -2Cxy + const. With the opposite sign convention for psi, the signs of psi in (1b) and phi in (2b) reverse.

## Check output
```
1a u = (2*C*x, 2*C*y) div = 4*C
1b u = (2*C*x, -2*C*y) div = 0, psi = 2Cxy
2a u = (2*C*y, -2*C*x) curl = -4*C
2b u = (-2*C*y, -2*C*x) curl = 0, phi = -2Cxy
2a circulation = -4*pi*C*R**2 ; 1a outflux = 4*pi*C*R**2
1a streamline invariant atan2(y, x) drift 2.8e-16 end [4.95303242 1.98121297]
1b streamline invariant x*y drift 3.2e-12 end [4.95303242 0.08075861]
2a streamline invariant x**2 + y**2 drift 5.3e-12 end [ 0.37062992 -1.01125341]
2b streamline invariant x**2 - y**2 drift 3.7e-12 end [ 1.62723729 -1.34458216]
ALL OK
```

## Confidence
High. Every result was derived by hand and confirmed symbolically and by integrating particle paths.
