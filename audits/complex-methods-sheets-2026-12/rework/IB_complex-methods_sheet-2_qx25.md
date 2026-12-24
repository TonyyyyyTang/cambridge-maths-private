Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-2/qx25

transcription: ok (2003-04 sheet 2, p. 3, question 12, compared word for word; page 1 prints no conventions).

## Solution

Let s = √(a²-b²) > 0, ρ = (a-s)/b, c = (a+s)/2 > 0.
Since a > s, ρ > 0; since s² = (a-b)(a+b) > (a-b)², s > a-b, so ρ < 1.
Also 2cρ = (a²-s²)/b = b, and ρ² + 1 = 2aρ/b (ρ is a root of bρ²-2aρ+b = 0), so c(1+ρ²) = 2acρ/b = a.

On |z| = 1, z = e^{iθ}, cos θ = (z+1/z)/2 and
a + b cos θ = c(1+ρ²) + cρ(z+1/z) = c(1+ρz)(1+ρ/z) = c|1+ρz|², because 1/z is the conjugate of z and ρ is real.
Note log(a+(b/2)(z+1/z)) itself has branch points inside the circle at z = 0 and z = -ρ, so it cannot be used directly in the residue theorem; the factorisation avoids this.

For |z| < 1/ρ, Re(1+ρz) > 0, so the principal Log(1+ρz) is analytic there, a disc containing |z| <= 1, and Re Log(1+ρz) = ln|1+ρz|. Hence
ln(a+b cos θ) = Re[ ln c + 2 Log(1+ρe^{iθ}) ].

With dθ = dz/(iz),
∫_0^{2π} ln(a+b cos θ) dθ = Re ∮_{|z|=1} [ln c + 2 Log(1+ρz)]/(iz) dz.
The only singularity in |z| <= 1 is z = 0, a simple pole (removable if c = 1), with residue (ln c + 2 Log 1)/i = (ln c)/i. The contour integral is 2πi (ln c)/i = 2π ln c, which is real. So

∫_0^{2π} log(a+b cos θ) dθ = 2π log[ (a+√(a²-b²))/2 ].

## Final answer
As stated in the question.

## Check output
```
factorisation a + b cos = c (1+rho z)(1+rho/z) ok
residue at 0 = log c
2.0 1.0 3.91951832752493 3.91951832752493
5.0 4.0 8.71034436121441 8.71034436121441
1.001 1.0 -4.07420300214765 -4.07420300214765
10.0 0.01 14.467567254034 14.467567254034
all ok
```

Confidence: very high.
