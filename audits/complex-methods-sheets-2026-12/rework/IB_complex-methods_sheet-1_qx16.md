Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-1/qx16

## Transcription
`transcription: ok`. Compared word for word with printed question 5, page 1 of the archived PDF (render at 150 dpi). No sheet-wide convention applies.

## Solution

Steady heat conduction in a uniform medium with no sources (away from the origin) gives Laplace's equation for the temperature T. The isotherms fill the plane without the origin, so this is the domain.

**Temperature.** T is constant on each circle, so T = F(s), s = x^2+y^2 > 0, with F twice differentiable (F(s) = T(sqrt s, 0)).
T_x = 2xF', T_xx = 2F' + 4x^2 F'', similarly in y; so 0 = 4F' + 4sF'' = 4 (sF')'. Hence sF' = constant and
T = (A/2) log(x^2+y^2) + B = A log r + B, A, B real constants.
A must be non-zero: otherwise T is uniform and the circles are not its level curves. For A non-zero T is strictly monotone in r, so its level curves are exactly the circles; on x^2+y^2 = alpha, T = (A/2) log alpha + B.

**Harmonic conjugate.** T_x = Ax/(x^2+y^2) = V_y, T_y = Ay/(x^2+y^2) = -V_x. In polars V_theta = r T_r = A, V_r = -(1/r) T_theta = 0, so V = A theta + C, i.e. V = A arg z + C (A arctan(y/x) + C in x > 0). T + iV = A log z + B + iC. V is multivalued on the punctured plane (it increases by 2 pi A round the origin), so a single-valued conjugate needs a cut plane, e.g. without the negative real axis.

**Flux lines.** Heat flux q = -k grad T = -(kA/r) e_r, radial. By Cauchy-Riemann grad T . grad V = 0, so flux lines are V = constant: theta = constant, half-lines from the origin, y = x tan(beta) (y = mx, together with x = 0), one half on each side of the origin. Heat flows outward if A < 0 (hot centre) and inward if A > 0. Heat crossing each circle per unit length is -2 pi k A, independent of r: a line source or sink at the origin.

**Sketch must show:** circles centred at the origin, half-lines from the origin crossing them at right angles, arrows consistent with the sign of A, origin excluded. Equal temperature steps give radii in geometric progression.

## Final answers
T = (A/2) log(x^2+y^2) + B (A non-zero); V = A arg z + C; flux lines arg z = constant, i.e. y = mx and x = 0.

## Check output
```
Eq(F(s), C1 + C2*log(s))
harmonic, Cauchy-Riemann, radial flux -kA/r, orthogonality: ok
```
Confidence: high.
