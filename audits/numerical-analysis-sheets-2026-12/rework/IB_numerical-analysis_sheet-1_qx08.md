Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-1/qx08

transcription: ok. Compared word for word with printed question 8 on page 2 of the archived PDF. The head of the sheet (page 1) prints no conventions.

## Solution

Exactness for all cubics gives exactness on P_3: if q has degree at most 2, then q = (x^3+q) - x^3, and both the integral and the rule are linear.

**Nodes: the orthogonality is necessary.** Suppose the rule is exact on P_3 and put q(x) = (x-x1)(x-x2). For any linear l, q l is in P_3 and vanishes at both nodes, so int_0^1 q l dx = a1*0 + a2*0 = 0. So q is the monic quadratic orthogonal to all linear polynomials for (f,g) = int_0^1 f g dx.

Write q = x^2 + b x + c. Orthogonality to 1 and x gives

- 1/3 + b/2 + c = 0
- 1/4 + b/3 + c/2 = 0

Twice the second minus the first: 1/6 + b/6 = 0, so b = -1, and then c = 1/2 - 1/3 = 1/6. So q = x^2 - x + 1/6, with zeros

  x1, x2 = 1/2 -+ sqrt(1 - 2/3)/2 = 1/2 -+ sqrt(3)/6 = 1/2 -+ 1/(2 sqrt 3).

They are distinct and lie in (0,1) (about 0.2113 and 0.7887).

**Weights.** Exactness for 1 and x: a1 + a2 = 1 and a1 x1 + a2 x2 = 1/2. Put d = sqrt(3)/6. The second reads (a1+a2)/2 + d(a2-a1) = 1/2, so a1 = a2, hence a1 = a2 = 1/2.

**Sufficiency / verification.** With x1,2 = 1/2 -+ d and d^2 = 1/12:

- f=1: 1/2 + 1/2 = 1 = int 1.
- f=x: (x1+x2)/2 = 1/2 = int x.
- f=x^2: (x1^2+x2^2)/2 = 1/4 + d^2 = 1/4 + 1/12 = 1/3 = int x^2.
- f=x^3: (x1^3+x2^3)/2 = 1/8 + 3*(1/2)*d^2 = 1/8 + 1/8 = 1/4 = int x^3.

By linearity the rule is exact on all of P_3. For x^4 it gives 7/36, not 1/5, so cubics are the limit.

## Final answer

a1 = a2 = 1/2, x1 = 1/2 - sqrt(3)/6, x2 = 1/2 + sqrt(3)/6 (unique up to swapping the nodes).

## Check output (IB_numerical-analysis_sheet-1_qx08_check.py)

```
x^0: rule 1 = integral 1
x^1: rule 1/2 = integral 1/2
x^2: rule 1/3 = integral 1/3
x^3: rule 1/4 = integral 1/4
x^4: rule 7/36, integral 1/5, not exact
moment equations: [{a1: 1/2, a2: 1/2, x1: 1/2 - sqrt(3)/6, x2: sqrt(3)/6 + 1/2}, {a1: 1/2, a2: 1/2, x1: sqrt(3)/6 + 1/2, x2: 1/2 - sqrt(3)/6}]
unique up to swapping the nodes: ok
```

Confidence: very high.
