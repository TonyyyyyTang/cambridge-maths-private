Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-3/qx21

transcription: ok. Compared word for word with 2007-08 sheet 3, printed page 2, question 8. Sheet convention (same page): F(s) = int_0^oo e^{-st} f(t) dt.

## Transforms
s > 0 real, t = x^2/s, dt = 2x dx/s:
  L{t^{-1/2}} = int_0^oo (sqrt(s)/x) e^{-x^2} 2x/s dx = (2/sqrt s)(sqrt(pi)/2) = sqrt(pi/s).
Parts, boundary terms t^{1/2}e^{-st} vanishing at 0 and oo:
  L{t^{1/2}} = (1/(2s)) int_0^oo t^{-1/2}e^{-st} dt = sqrt(pi)/(2 s^{3/2}).
Both integrals converge absolutely and are analytic in Re s > 0, so by the identity theorem the formulae hold there with the principal branch s^{1/2} = |s|^{1/2}e^{i arg s/2}, -pi < arg s < pi (cut on the negative real axis).

## Inversion, t > 0
Bromwich line Re s = c > 0. Closed anticlockwise contour: line from c-iY to c+iY; arc |s| = R (Y = sqrt(R^2-c^2)) to -R above the cut; in along the top of the cut to -eps; clockwise circle |s| = eps; out along the bottom to -R; arc back to c-iY. The integrand is analytic inside: total 0.

Large arcs, F = C s^{-a}, a = 1/2 or 3/2, |F| = C R^{-a}:
- 0 <= Re s <= c: each piece has length R arcsin(c/R) <= pi c/2, |e^{st}| <= e^{ct}: O(R^{-a}) -> 0.
- Re s <= 0: with |s| = R, sin x >= 2x/pi: int <= C R^{1-a} int_0^{pi/2} e^{-2Rt x/pi} dx <= C pi R^{-a}/(2t) -> 0. (needs t > 0)

(i) F = sqrt(pi) s^{-1/2}. Above s = r e^{i pi}, s^{1/2} = i sqrt r; inward int = int_eps^R sqrt(pi) e^{-rt}/(i sqrt r) dr. Below s^{1/2} = -i sqrt r; outward int = the same. Circle <= 2 pi eps sqrt(pi/eps) e^{eps t} -> 0. So
  Bromwich int = -(2 sqrt(pi)/i) int_0^oo r^{-1/2}e^{-rt} dr = 2i sqrt(pi) sqrt(pi/t) = 2 pi i t^{-1/2},
  f(t) = t^{-1/2}. Verified.

(ii) F = (sqrt(pi)/2) s^{-3/2}. The small circle now does NOT vanish (it is O(eps^{-1/2})). Above s^{3/2} = -i r^{3/2}, below +i r^{3/2}; the two cut integrals (without the factor sqrt(pi)/2) add to
  2i int_eps^R r^{-3/2}e^{-rt} dr = 2i( 2 eps^{-1/2}e^{-eps t} - 2t int_eps^R r^{-1/2}e^{-rt} dr ) + o(1).
Circle, clockwise pi to -pi: e^{st} = 1+O(eps) gives [-2 s^{-1/2}] + O(eps^{1/2}) = -2 eps^{-1/2}(e^{i pi/2} - e^{-i pi/2}) + O(eps^{1/2}) = -4i eps^{-1/2} + O(eps^{1/2}).
The divergences cancel; the sum tends to -4it sqrt(pi/t) = -4i sqrt(pi t). So Bromwich int = (sqrt(pi)/2) 4i sqrt(pi t) = 2 pi i sqrt t and f(t) = t^{1/2}. Verified.
Alternative: e^{st}s^{-3/2} = d/ds(-2 s^{-1/2}e^{st}) + 2t s^{-1/2}e^{st}; the boundary terms vanish at c +- i oo, giving t * t^{-1/2} = t^{1/2} from (i).

For t < 0, closing on the right (no singularities) gives 0.

## Final answers
L{t^{-1/2}} = sqrt(pi/s); L{t^{1/2}} = sqrt(pi)/(2 s^{3/2}); inversion returns t^{-1/2} and t^{1/2} for t > 0.
A complete solution must: specify the branch, bound the large arcs including the strip 0 <= Re s <= c, and deal with the divergent small circle in (ii) (or avoid it by parts).

## Check output
```
forward transforms ok (real and complex s, principal branch)
t^-1/2 | closed contour sum 8.4e-25 | -(cut+circle)/(2 pi i) = 0.8770580193 | target 0.8770580193 | arcs 1.29
   eps=1e-8: (0.8770580193 - 1.160748158e-31j) | circle alone (-7.2932e-31 - 0.00070898j)
t^1/2 | closed contour sum 4.95e-25 | -(cut+circle)/(2 pi i) = 1.140175425 | target 1.140175425 | arcs 0.0108
   eps=1e-8: (1.140175425 + 5.803779963e-24j) | circle alone (3.6466e-23 - 35449.0j)
ALL CHECKS PASS
```

Confidence: high (>99%).
