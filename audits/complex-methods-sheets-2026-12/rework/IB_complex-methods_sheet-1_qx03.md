Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-1/qx03

transcription: ok (page 1 of the archived sheet, compared word for word). The printed question number carries a star (optional question); the star is a label, not question text. No convention at the head of the sheet affects this question.

## Solution

**Bookwork.** If f = u + iv is analytic on an open set, u and v are smooth and u_x = v_y, u_y = -v_x. Hence v_xx + v_yy = -(u_y)_x + (u_x)_y = 0, so Im f is harmonic.

**Real and imaginary parts of w.** For z != i, multiply above and below by the conjugate of i - z = -x + i(1-y):

(i+z)(-x - i(1-y)) = (x + i(1+y))(-x - i(1-y))
 = -x^2 + (1+y)(1-y) - ix[(1-y) + (1+y)] = 1 - x^2 - y^2 - 2ix.

So w = (1 - x^2 - y^2 - 2ix)/|i-z|^2, and where x^2 + y^2 != 1

Im w / Re w = -2x/(1 - x^2 - y^2) = 2x/(x^2+y^2-1).

**Domain.** phi is undefined on |z| = 1, which contains both z = i (pole of w) and z = -i (zero of w). Off that circle w is analytic, Re w != 0, and in particular w != 0. Take tan^{-1} to be the principal value, in (-pi/2, pi/2).

- |z| < 1: Re w > 0. The principal Log is analytic on the right half-plane, so Log w(z) is analytic, and Im Log w = Arg w in (-pi/2, pi/2) has tangent Im w/Re w. Hence phi = Im Log w.
- |z| > 1: Re w < 0, so Re(-w) > 0, Log(-w) is analytic, and (-w) has the same ratio Im/Re. Hence phi = Im Log(-w).

In each region phi is the imaginary part of an analytic function, so it is harmonic. QED

**On the circle.** The principal value jumps by +-pi across |z| = 1 (x != 0). Any other branch of tan^{-1} differs by a constant multiple of pi on each side, so it is harmonic too; choosing the branches to match gives a local continuous branch of arg w, harmonic across the circle away from z = +-i.

## Final answer
phi = Im Log w on |z|<1 and phi = Im Log(-w) on |z|>1, so phi is harmonic wherever it is defined (x^2+y^2 != 1).

## Check output
```
w = (1-x^2-y^2-2ix)/|i-z|^2: ok
Laplacian of phi = 0 symbolically: ok
phi = Im Log w (|z|<1), Im Log(-w) (|z|>1): ok at [1050, 18948] points
jump across |z|=1 at angle 0.3 = 3.14159
jump across |z|=1 at angle 2.0 = -3.14159
jump across |z|=1 at angle 4.0 = -3.14159
```

Confidence: very high.
