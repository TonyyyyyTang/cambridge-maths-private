Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-2/qx03

**Transcription: ok.** Compared word for word with printed page 1, question 3 (rendered at 150 dpi). The star is a margin symbol in print and an inline "(*)" in the packet; the wording and formulae are identical. The sheet head says starred parts are optional.

## Solution

**Laurent series in 0<|z|<π.** sin²z = z²(1 - z²/6 + z⁴/120 - ...)² = z²(1 - z²/3 + 2z⁴/45 - ...). Inverting,
1/sin²z = z^{-2}(1 + z²/3 + (1/9 - 2/45)z⁴ + ...) = **z^{-2} + 1/3 + z²/15** + ...
The zeros of sin are exactly nπ, so z²/sin²z (value 1 at 0) is analytic in |z|<π and its Taylor series converges there; hence the expansion holds for 0<|z|<π.

**g has only removable singularities in |z|<2π.** The only zeros of sin z there are 0, ±π, so g is analytic except at these points.
- z=0: f - z^{-2} = 1/3 + z²/15 + ... near 0; the terms (z±π)^{-2} are analytic at 0. So g is bounded near 0: removable.
- z=±π: f has period π, so f(z) - (z∓π)^{-2} = 1/3 + (z∓π)²/15 + ...; the other two subtracted terms are analytic there. Removable.

**Removal.** Put G=g away from 0, ±π, and G = lim g at those points:
G(0) = 1/3 - 2/π²; G(±π) = 1/3 - 1/π² - 1/(4π²) = 1/3 - 5/(4π²).
Near each point G equals the sum of a convergent power series, so G is analytic in |z|<2π.

**Taylor series of G.** For |z|<π, differentiating the geometric series,
(z+π)^{-2} + (z-π)^{-2} = Σ_{n≥0} 2(2n+1) z^{2n}/π^{2n+2} = 2/π² + 6z²/π⁴ + 10z⁴/π⁶ + ...
So near 0
**G(z) = (1/3 - 2/π²) + (1/15 - 6/π⁴) z² + (2/189 - 10/π⁶) z⁴ + ...**
General term: with 1/sin²z = z^{-2} + Σ a_{2n} z^{2n}, a_{2n} = (-1)^n 2^{2n+2}(2n+1)B_{2n+2}/(2n+2)! (from -d/dz cot z), the coefficient is a_{2n} - 2(2n+1)/π^{2n+2} = 2(2n+1)(ζ(2n+2)-1)/π^{2n+2}.

**Convergence in |z|<2π.** G is analytic in the whole disc |z|<2π, so by Taylor's theorem its Taylor series about 0 converges to G throughout it, although the two series subtracted above converge only for |z|<π. Coefficients are fixed by derivatives of G at 0, so the calculation near 0 determines them. (Radius exactly 2π: double poles at ±2π.)

**Laurent series in π<|z|<2π.** There f = G + z^{-2} + (z+π)^{-2} + (z-π)^{-2}. For |z|>π,
(z+π)^{-2} + (z-π)^{-2} = Σ_{n≥1} 2(2n-1)π^{2n-2} z^{-2n} = 2/z² + 6π²/z⁴ + ...
All terms are even. Therefore
f(z) = ... + 6π²/z⁴ + **3/z² + (1/3 - 2/π²) + (1/15 - 6/π⁴) z²** + ...
By uniqueness of Laurent series this is the expansion in the annulus. Both constants are nonzero (0.13069..., 0.0050708...).

## Final answers
0<|z|<π: z^{-2} + 1/3 + z²/15. π<|z|<2π central terms: 3z^{-2}, 1/3 - 2/π², (1/15 - 6/π⁴)z². G as above, G(0)=1/3-2/π², G(±π)=1/3-5/(4π²).

## Check output
```
0<|z|<pi: 2*z**4/189 + z**2/15 + 1/3 + z**(-2)
Taylor coefficients of G: [1/3 - 2/pi**2, 1/15 - 6/pi**4, 2/189 - 10/pi**6] [0.13069097, 0.0050707731, 0.00018039585]
annulus pi<|z|<2pi, c_-6 = 974.09091034 expected 974.09091034
annulus pi<|z|<2pi, c_-4 = 59.2176264065 expected 59.2176264065
annulus pi<|z|<2pi, c_-3 = 3.74324754719e-31 expected 0.0
annulus pi<|z|<2pi, c_-2 = 3.0 expected 3.0
annulus pi<|z|<2pi, c_-1 = 8.61830538954e-33 expected 0.0
annulus pi<|z|<2pi, c_0 = 0.130690966049 expected 0.130690966049
annulus pi<|z|<2pi, c_1 = -1.28618625851e-33 expected 0.0
annulus pi<|z|<2pi, c_2 = 0.00507077313856 expected 0.00507077313856
annulus pi<|z|<2pi, c_4 = 0.000180395849052 expected 0.000180395849052
limits of g at 0, pi, -pi: 0.130690966049 0.206681854506 0.206681853055
radius^2 estimates: [39.48135598, 39.47841849] expect 39.47841760
|w|=5: |series-g| = 7.43e-12
ALL ASSERTIONS PASSED
```

Confidence: very high.
