Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-2/qx17

transcription: ok. Compared word for word with the printed 2007 sheet 2, page 1, question 1. The orientation is not printed; I take it anticlockwise.

## Solution

Principal branch: z^{1/2} = |z|^{1/2} e^{i arg z/2}, -pi < arg z <= pi, with the cut along the negative real axis.

**(i) |z| = 1**, z = e^{it}, -pi < t <= pi, dz = i e^{it} dt.

- zbar = e^{-it}, so the integral is int i dt = 2 pi i.
- z^{1/2} = e^{it/2} on this range, so the integral is int_{-pi}^{pi} i e^{3it/2} dt = (2/3)[e^{3it/2}] = (2/3)(e^{3 pi i/2} - e^{-3 pi i/2}) = (2/3)(-i - i) = -4i/3.
  It is non-zero because the circle crosses the cut at z = -1, so Cauchy's theorem does not apply.

**(ii) |z - 1| = 1**, z = 1 + e^{it}, dz = i e^{it} dt.

- zbar = 1 + e^{-it}, so the integral is int (i e^{it} + i) dt = 0 + 2 pi i = 2 pi i.
- z^{1/2}: every point of the closed disc other than z = 0 has Re z > 0, so the circle meets the cut only at its end z = 0. The integrand is not analytic at that point, so Cauchy's theorem needs a limiting argument. On the open arc from t = -pi + e to pi - e the function F(z) = (2/3) z^{3/2} (principal) is analytic with F' = z^{1/2}. The integral over the arc is F(end) - F(start). Both ends tend to 0 and |F| = (2/3)|z|^{3/2} -> 0. The integrand is bounded, so the omitted arcs contribute O(e). Hence the integral is 0.

## Final answers (anticlockwise)
(i) 2 pi i and -4i/3; (ii) 2 pi i and 0.

## Check output
```
exact: zbar (i) 2*I*pi | sqrt (i) -4*I/3 | zbar (ii) 2*I*pi
zbar (i) numeric error < 1e-8: True
sqrt (i) numeric error < 1e-8: True
zbar (ii) numeric error < 1e-8: True
sqrt (ii) numeric error < 1e-8: True
```

Confidence: very high.
