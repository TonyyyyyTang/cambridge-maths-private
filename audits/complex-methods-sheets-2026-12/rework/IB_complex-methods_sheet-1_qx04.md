Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-1/qx04

transcription: ok (page 1 of the archived sheet, compared word for word). No convention at the head of the sheet affects this question.

## Solution

**Harmonic.**
phi_x = e^x(x cos y - y sin y + cos y), phi_xx = e^x(x cos y - y sin y + 2cos y),
phi_y = -e^x(x sin y + sin y + y cos y), phi_yy = -e^x(x cos y + 2cos y - y sin y).
The sum phi_xx + phi_yy is 0 on all of R^2.

**Conjugate.** Need psi_y = phi_x and psi_x = -phi_y. Integrating the first in y, with int y sin y dy = -y cos y + sin y,
psi = e^x[x sin y + y cos y - sin y + sin y] + g(x) = e^x(x sin y + y cos y) + g(x).
Then psi_x = e^x(x sin y + y cos y + sin y) + g'(x), and -phi_y = e^x(x sin y + sin y + y cos y), so g' = 0.
psi = e^x(x sin y + y cos y) + c.

**Orthogonal family.** By Cauchy-Riemann, grad phi . grad psi = phi_x psi_x + phi_y psi_y = -phi_x phi_y + phi_y phi_x = 0. Each gradient is normal to the level curves of its function, so where the gradients are non-zero the curves psi = const cut the curves phi = const at right angles. The family is
e^x(x sin y + y cos y) = const.
|grad phi|^2 = |grad psi|^2 = |f'|^2 = e^{2x}((x+1)^2 + y^2), which vanishes only at (-1,0). There the level curves through the point cross themselves and the statement of orthogonality has no meaning (f = -1/e + (z+1)^2/(2e) + ...).

**f(z).** f = phi + i psi = e^x[x(cos y + i sin y) + iy(cos y + i sin y)] = (x+iy)e^{x+iy}, so
f(z) = z e^z (+ ic, c real), entire, with Re f = phi.

**Is f(z) = phi(z,0) valid in general?** Here phi(z,0) = z e^z, and it works. In general it does not: phi = y gives phi(z,0) = 0, whereas f = -iz + ic.
Exactly when it works: suppose the domain is connected and contains an interval I of the real axis, and phi = Re f there. On I, f(x) = phi(x,0) + i psi(x,0). If phi(z,0) denotes the analytic function agreeing with phi(x,0) on I, then by the identity theorem f(z) = phi(z,0) + ic iff psi(x,0) = c on I, i.e. iff psi_x(x,0) = -phi_y(x,0) = 0 on I. For the given phi, phi_y(x,0) = 0, which is why it works.
What does work in general (near I): f'(z) = phi_x - i phi_y, so f'(z) = phi_x(z,0) - i phi_y(z,0), then integrate.

## Final answers
- conjugate psi = e^x(x sin y + y cos y) + c
- orthogonal family e^x(x sin y + y cos y) = const (away from z = -1, where grad phi = 0)
- f(z) = z e^z + ic
- No in general (phi = y is a counterexample); valid up to an imaginary constant iff phi_y(x,0) = 0.

## Check output
```
phi harmonic: ok
Cauchy-Riemann for (phi,psi): ok
grad phi . grad psi = 0: ok
z e^z = phi + i psi: ok
|grad phi|^2 = e^{2x}((x+1)^2+y^2), zero only at z=-1: ok
phi(z,0) = z e^z: ok
series of z e^z about -1: -exp(-1) + Z**2*exp(-1)/2 + Z**3*exp(-1)/3 + O(Z**4) (Z = z+1)
phi=y: phi(z,0) = 0 , f' = -I -> f = -iz
general formula gives f' = (z+1)e^z here: ok
```

Confidence: very high.
