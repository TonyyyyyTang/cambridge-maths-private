Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-3/qx01

transcription: ok. Compared with page 1 of sheet-3.pdf, question 1: all 16 entries, b and the emphasis on "all" (twice) match. The sheet has no head-of-sheet conventions.

## Solution
Let A = LU with L unit lower triangular and U upper triangular. Compare entries in order; each step is forced unless stated.

Row 1 of U: (10, 6, -2, 1). Column 1 of L: l21 = 1, l31 = -1/5, l41 = 1/10 (u11 = 10 is not zero).
Row 2 of U: u22 = 10-6 = 4, u23 = -5+2 = -3, u24 = 0-1 = -1.
Column 2 of L: l32 = (2 + 6/5)/4 = 4/5, l42 = (3 - 3/5)/4 = 3/5.
Row 3 of U: u33 = -2 - (2/5) + (12/5) = 0, u34 = 1 + 1/5 + 4/5 = 2.
Entry (4,3): (1/10)(-2) + (3/5)(-3) + l43 u33 = -2 + 0*l43 = -2 = a43. This holds for every l43, so l43 = s is free.
Entry (4,4): 1/10 - 3/5 + 2s + u44 = 3, so u44 = 7/2 - 2s.

So the factorizations are exactly, for s in R,

L = [1 0 0 0; 1 1 0 0; -1/5 4/5 1 0; 1/10 3/5 s 1],
U = [10 6 -2 1; 0 4 -3 -1; 0 0 0 2; 0 0 0 7/2-2s].

Solve Ax = b with b = (-2, 0, 2, 1)^T. Take s = 0 (any s works).
Ly = b: y1 = -2; y2 = 0 + 2 = 2; y3 = 2 - 2/5 - 8/5 = 0; y4 = 1 + 1/5 - 6/5 - s*0 = 0. So y = (-2, 2, 0, 0)^T for every s.
Ux = y: rows 3 and 4 give 2x4 = 0 and (7/2)x4 = 0, so x4 = 0. x3 = t is free. Row 2: 4x2 = 2 + 3t. Row 1: 10x1 = -2 - 6x2 + 2t = -5 - 5t/2.

  x = (-1/2, 1/2, 0, 0)^T + t(-1/4, 3/4, 1, 0)^T, t in R.

L is invertible, so Ax = b is equivalent to Ux = y and these are all the solutions. Direct check: row 1: -5-5t/2+3+9t/2-2t = -2; row 2: -5-5t/2+5+15t/2-5t = 0; row 3: 1+t/2+1+3t/2-2t = 2; row 4: -1/2-t/4+3/2+9t/4-2t = 1.

## Final answers
One-parameter family of LU factorizations with l43 = s free, u33 = 0, u34 = 2, u44 = 7/2 - 2s; solutions x = (-1/2 - t/4, 1/2 + 3t/4, t, 0)^T.

## Check output
```
all factorizations: [{l21: 1, l31: -1/5, l32: 4/5, l41: 1/10, l42: 3/5, l43: 7/4 - u44/2, u11: 10, u12: 6, u13: -2, u14: 1, u22: 4, u23: -3, u24: -1, u33: 0, u34: 2}]
L(s)U(s)=A for all s
leading minors [10, 40, 0, 0] rank 3
y Matrix([[-2, 2, 0, 0]])
solutions {(-x3/4 - 1/2, 3*x3/4 + 1/2, x3, 0)}
null [Matrix([
[-1/4],
[ 3/4],
[   1],
[   0]])]
family verified
```

Confidence: very high.
