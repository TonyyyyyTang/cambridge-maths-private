Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-3/qx15

transcription: ok. Compared word for word with the printed question 5 on page 2 of sheet-3.pdf (E.J. Hinch, November 2004). The head of the sheet (page 1) prints no conventions.

## Solution

**Relation.** Let h(x) be the depth. The flow is steady and u is uniform over the section.
Mass: u h w = U H W.
Bernoulli on the surface streamline, where p = p_atm; the vertical velocity is negligible because the variation is slow:
u²/2 + g h = U²/2 + g H (the bottom is horizontal, so the surface height is h).
Hence h/H = 1 + (U² - u²)/(2gH) = 1 + F²/2 - (F²/2) u²/U², and W/w = (u/U)(h/H), which is the stated relation.

**Sketch.** Put s = u/U and f(s) = s(1 + F²/2 - F² s²/2), s ≥ 0.
- f(0) = 0 with slope 1 + F²/2; f is zero again at s_0 = sqrt(1 + 2/F²), where the depth vanishes. Only 0 < s < s_0 is physical.
- f' = 1 + F²/2 - 3F² s²/2, so there is one maximum, at s_c = sqrt((2+F²)/(3F²)), with f(s_c) = M = ((2+F²)/3)^{3/2}/F. f is strictly increasing before s_c and strictly decreasing after; f'' < 0 for s > 0.
- f(1) = 1. s_c > 1 iff F < 1. So (1,1) is on the rising branch if F < 1, on the falling branch if F > 1, and at the maximum if F = 1.
- M ≥ 1, with equality iff F = 1 (since f(1) = 1 and the maximum is unique).
The sketch must show the zero at 0, the single maximum, the zero at s_0, the level W/w = 1 meeting the curve twice (s = 1 and s = V/U), and which of the two is upstream for F < 1 and F > 1.

**Deduction about W/w.** Far downstream f(V/U) = 1 = f(1) with V ≠ U. By the shape of f, 1 and V/U lie strictly on opposite sides of s_c (so F ≠ 1). u is continuous, so by the intermediate value theorem u/U = s_c at some x. There W/w = M. Everywhere W/w = f(u/U) ≤ M. So W/w attains the maximum value M > 1 in the region of varying width: the river has a narrowest section, of width
w_min = W F (3/(2+F²))^{3/2} < W.
This is the exact value: a narrower channel is impossible, and with a wider minimum u would have to return to U. At that section w' = 0 and u² = g h, because h/H = (2+F²)/3 = F² s_c². The flow changes there from subcritical to supercritical (F < 1) or the reverse (F > 1).
While u is between U and V, W/w > 1. The data do not exclude u leaving that interval somewhere, i.e. places where w > W; what is forced is that the minimum width takes the value above.

**Downstream.** f(s) = 1 gives (s - 1)(F² s(s+1)/2 - 1) = 0. With s ≠ 1, s² + s - 2/F² = 0, whose positive root is
V = (U/2)( sqrt(1 + 8/F²) - 1 ).
Mass with w = W: depth = H U/V = 2H/( sqrt(1+8/F²) - 1 ) = (F² H/4)(1 + sqrt(1 + 8/F²)).
V > U and shallower if F < 1; V < U and deeper if F > 1.

## Final answers
- W/w attains exactly the maximum ((2+F²)/3)^{3/2}/F > 1, at a narrowest section where u² = gh.
- V = (U/2)( sqrt(1 + 8/F²) - 1 ), with F² = U²/(gH), F ≠ 1.
- Depth far downstream = HU/V = (F² H/4)(1 + sqrt(1 + 8/F²)).

## Check output (rework/IB_fluid-dynamics_sheet-3_qx15_check.py)
```
relation W/w = f(u/U): ok
max at s_c, value ((2+F^2)/3)^{3/2}/F, local Froude number 1: ok
V/U, depth/H (mass and Bernoulli both satisfied): ok
s_c strictly between 1 and V/U; V>U iff F<1; f>1 between: ok
F=1 gives V=U only: ok
ALL PASS
```

Confidence: high.
