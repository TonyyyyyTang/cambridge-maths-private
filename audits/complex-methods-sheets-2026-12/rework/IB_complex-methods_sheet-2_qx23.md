Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-2/qx23

transcription: ok (2006-07 sheet 2, p. 3, question 14, compared word for word; page 1 prints no conventions).

## Solution

a may be complex. "ia not an integer" includes a != 0.

**Contour.** C_N: the square with vertices R(±1±i), R = (N+1/2)π, N >= 0, anticlockwise.
- Vertical sides z = ±R+iy: by periodicity cot z = cot(±π/2+iy) = -tan(iy) = -i tanh y, so |cot z| <= 1.
- Horizontal sides z = x±iR: |cot z| = |e^{2iz}+1|/|e^{2iz}-1| <= (1+e^{-2R})/(1-e^{-2R}) = coth R <= coth(π/2) (for the lower side use that cot is odd).

So |cot z| <= K := coth(π/2) on every C_N, with K independent of N. On C_N, |z| >= R, and the length is 8R.

**First sum.** For R > π|a|, |∮ f dz| <= 8R K/(R²-π²|a|²) -> 0.
Poles inside C_N (N large):
- z = nπ, |n| <= N: sin z has a simple zero, cot z has residue cos(nπ)/cos(nπ) = 1, and z²+π²a² = π²(n²+a²) != 0 because n = ±ia is excluded. Residue 1/(π²(n²+a²)).
- z = ±iπa: distinct (a != 0), not multiples of π (ia not an integer), so cot is analytic there. Residue at iπa: cot(iπa)/(2iπa) = -i coth(πa)/(2iπa) = -coth(πa)/(2πa); at -iπa the same, since cot is odd. (If cot(iπa)=0 the point is removable and the formula correctly gives 0.)

Residue theorem and N -> ∞: lim Σ_{|n|<=N} 1/(π²(n²+a²)) = coth(πa)/(πa). The series converges absolutely (compare 1/n²), so the symmetric limit is the two-sided sum:
Σ 1/(n²+a²) = (π/a) coth(πa).

**Second sum.** g(z) = cot z/(z+πa)², a not an integer. |∮ g dz| <= 8RK/(R-π|a|)² -> 0.
Residue at nπ: 1/(π²(n+a)²). At z = -πa (not a multiple of π) g has a pole of order at most two with residue (cot)'(-πa) = -cosec²(πa). Hence
Σ 1/(n+a)² = π²/sin²(πa).

**Limit a -> 0.** The n = 0 term is 1/a² in both; remove it. For 0 < |a| <= 1/2 (then neither a nor ia is an integer):

(1) 2 Σ_{n>=1} 1/(n²+a²) = (π/a)coth(πa) - 1/a².
(2) Σ_{n>=1} [1/(n+a)² + 1/(n-a)²] = π²/sin²(πa) - 1/a².

For n >= 1, |a| <= 1/2: |n²+a²| >= n²-1/4 >= 3n²/4 and |n±a| >= n-1/2 >= n/2. So the terms are bounded by 4/(3n²) and 8/n² respectively. By the Weierstrass M-test both series converge uniformly on |a| <= 1/2; the terms are continuous, so the sums are continuous at a = 0, and the limit may be taken term by term. Both left sides tend to 2 Σ 1/n².

Right sides: coth x = 1/x + x/3 + O(x³), so (1) = π²/3 + O(a²). sin²x = x²(1 - x²/3 + O(x⁴)), so 1/sin²x = 1/x² + 1/3 + O(x²), and (2) = π²/3 + O(a²).

Hence Σ_{n>=1} 1/n² = π²/6 from each.

## Final answers
(π/a)coth(πa); π²/sin²(πa); Σ1/n² = π²/6 both ways, by uniform convergence (M-test) after removing the n = 0 term.

## Check output
```
residues ok
max |cot| on squares 1.090331411 <= coth(pi/2) = 1.090331411
both sums ok for real and complex a
expansions: pi**2/3 - pi**4*a**2/45 + O(a**3) | pi**2/3 + pi**4*a**2/15 + O(a**3)
sum 1/n^2 = pi^2/6 from each
```

Confidence: very high.
