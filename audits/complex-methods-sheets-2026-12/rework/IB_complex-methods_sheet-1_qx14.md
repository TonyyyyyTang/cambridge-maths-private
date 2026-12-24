Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-1/qx14

## Transcription
`transcription: ok`. Compared word for word with printed question 12, page 2 of the archived PDF (render at 150 dpi), including the printed spellings "centered", "center", "cofocal" and the italic title. No sheet-wide convention applies.

## Solution

**Non-conformal points.** f is analytic on C\{0}, with f'(z) = (1 - 1/z^2)/2, which vanishes exactly at z = 1 and z = -1. Elsewhere on C\{0} f' is non-zero, so f is conformal. (At z = 0 f has a simple pole and is not defined as a map into C; into the Riemann sphere it is conformal there, since 1/f = 2z/(1+z^2) has derivative 2 at 0.)

Exactly, f(z) - 1 = (z-1)^2/(2z) and f(z) + 1 = (z+1)^2/(2z). So near z = 1, f(z) - 1 = (1/2)(z-1)^2 (1+o(1)), and near z = -1, f(z) + 1 = -(1/2)(z+1)^2 (1+o(1)).
A curve leaving z = 1 in direction e^{i a} has image leaving w = 1 in direction e^{2ia}; one leaving z = -1 in direction e^{ia} has image leaving w = -1 in direction -e^{2ia}. In both cases the angle a2 - a1 between two directions becomes 2(a2 - a1) (mod 2 pi): angles are doubled.

**Circles |z| = r > 1.** With z = r e^{it}, w = u+iv: u = (1/2)(r+1/r) cos t, v = (1/2)(r-1/r) sin t. With A = (r+1/r)/2 > B = (r-1/r)/2 > 0 this is the standard parametrisation of the whole ellipse u^2/A^2 + v^2/B^2 = 1, once round as t goes over [0, 2pi). A^2 - B^2 = 1 for every r, so the foci are (+-1, 0), independent of r: the ellipses are confocal.

**Unit circle.** r = 1: w = cos t. The image is the segment [-1, 1] of the real axis, covered twice (e^{it} and e^{-it} have the same image), with the ends +-1 covered once.

**Circle through 1, centre on x-axis, -1 inside.** Centre c real, radius |1-c|. -1 is inside iff |1+c| < |1-c| iff c < 0. Put c = -d, d > 0, radius R = 1+d:
C: |z+d| = 1+d, i.e. |z|^2 = 1 + 2d(1-x).
On C, |z| >= 1 with equality only at z = 1; so C encloses the closed unit disc except that it touches the circle at 1. Writing T = 1 - x in [0, 2+2d],
u = (x/2)(1+1/|z|^2) = x(1+dT)/(1+2dT),  v = (y/2)(1-1/|z|^2) = y d T/(1+2dT).
- f is injective on |z| >= 1 apart from e^{it} ~ e^{-it}: f(z1) = f(z2) iff (z1-z2)(1 - 1/(z1 z2)) = 0. So f is injective on C and the image is a simple closed curve.
- It is symmetric about the u-axis (f(conj z) = conj f(z)); v has the sign of y; du/dT = -(1+d+2dT+2d^2T^2)/(1+2dT)^2 < 0, so the upper half of C maps to a graph over the u-axis.
- It runs from u = 1 (image of z=1) to z = -1-2d, image u = -(1/2)(1+2d+1/(1+2d)) = -(1 + 2d^2/(1+2d)) < -1. There f' is non-zero, so the nose is smooth (vertical tangent). It surrounds the segment [-1,1] except at the end w = 1.
- At w = 1 there is a cusp: C is smooth at 1 (interior angle pi, tangent directions +i and -i); doubling gives both branches arriving in direction -1. With z = -d+(1+d)e^{ip}, w - 1 = ((1+d)^2/2)(-p^2 + i d p^3 + O(p^4)), so v ~ +- (sqrt2 d/(1+d)) (1-u)^{3/2}.
Hence the image is a symmetric ("Joukowski") aerofoil: rounded nose at u = -(1+2d^2/(1+2d)), cusped trailing edge at w = 1. For small d, v ~ +- d(1-u) sqrt(1-u^2), a thin aerofoil. The exterior of C maps one-to-one and conformally to the exterior of the aerofoil.

**Aerodynamics.** Two-dimensional incompressible irrotational flow has a complex potential W analytic outside the body with Im W constant on the body. That is preserved by the conformal map, so the known flow past C gives flow past the aerofoil. With Z = z+d, R = 1+d,
W = U(e^{-ia} Z + R^2 e^{ia}/Z) - (i G/2pi) log Z,
and the velocity in the w-plane is u - iv = (dW/dz)/f'(z), tending to 2U e^{-ia} at infinity. Since f'(1) = 0, the speed at the trailing edge is infinite unless dW/dz = 0 at z = 1 (Kutta condition). This gives G = -4 pi R U sin a. The trailing-edge speed is then finite, 2U cos a /R. With U_inf = 2U the Kutta-Joukowski lift is rho U_inf |G| = 2 pi rho (1+d) U_inf^2 sin a per unit span. Moving the centre off the real axis (still through 1) gives a cambered aerofoil.

## Final answers
- Not conformal at z = +-1 (f(+-1) = +-1); angles doubled.
- |z| = r -> ellipse semi-axes (r+-1/r)/2, foci +-1.
- |z| = 1 -> [-1,1] twice.
- Offset circle -> symmetric aerofoil, cusp at 1, nose at -(1+2d^2/(1+2d)).
- Application: flow past an aerofoil, Kutta condition, lift.

No sketch is requested; a figure would be a bonus.

## Check output
```
critical points +-1, f'' = +-1 (angles double): ok
circle r -> ellipse a=(r+1/r)/2, b=(r-1/r)/2, a^2-b^2=1: ok
angles doubled at +-1 numerically: ok
u monotone in x, leading edge -(1+2d^2/(1+2d)), cusp expansion: ok
circle outside unit disc; upper half circle -> upper graph: ok
streamline, Kutta condition, finite TE speed, lift 2 pi(1+d) rho Uinf^2 sin(alpha):  ok
```
Confidence: high.
