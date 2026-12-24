Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-2/qx14

transcription: ok. Compared word for word with the printed page 2, question 14. The number carries a margin asterisk (optional question), which is not part of the statement.

## Solution

Write P(z) = a_n z^n + ... + a_0 with n >= 1 and a_n != 0. Contours are simple, closed and anticlockwise. For I to exist, P must have no zero on gamma.

**No zeros enclosed.** P and P' are entire, so P'/P is analytic wherever P != 0. If P has no zero on or inside gamma, P'/P is analytic on and inside gamma, and Cauchy's theorem gives I = 0.

**Limit.** Put Q(z) = zP'(z) - nP(z) = sum_{j<n} (j-n) a_j z^j, since the z^n terms cancel. Then

P'/P = n/z + Q/(zP).

Let A = sum_{j<n} (n-j)|a_j|, and let R >= R_0 = max(1, 2 sum_{j<n}|a_j|/|a_n|). On |z| = R:

- |P| >= |a_n|R^n - R^{n-1} sum_{j<n}|a_j| >= |a_n|R^n/2 > 0, so no zero lies on the circle and I is defined;
- |Q| <= A R^{n-1}, using R >= 1.

The integral of n/z round |z| = R is 2 pi i n. Hence

|I - 2 pi i n| <= 2 pi R * A R^{n-1} / (R * |a_n| R^n/2) = 4 pi A/(|a_n| R) -> 0.

So I -> 2 pi i n.

**Deduction.** Suppose P had no zeros in C. Then no circle |z| = R encloses or meets a zero, so I = 0 for every R by the first part, and the limit is 0. But the limit is 2 pi i n != 0, as n >= 1. This is a contradiction, so P has at least one zero. The argument does not use the factorisation of P, which would be circular.

## Final answers
I = 0 if no zeros are enclosed; lim I = 2 pi i n with n = deg P >= 1; hence P has a zero.

## Check output
```
1 R>=R0: I/(2 pi i) = (1-0j)
2 R>=R0: I/(2 pi i) = (2+0j)
3 R>=R0: I/(2 pi i) = (3+0j)
4 R>=R0: I/(2 pi i) = (4+0j)
5 R>=R0: I/(2 pi i) = (5+0j)
6 R>=R0: I/(2 pi i) = (6+0j)
no zeros enclosed 0 0.9 True
no zeros enclosed 3 1.5 True
no zeros enclosed (-2+1j) 0.7 True
zP'-nP = sum_{j<n}(j-n)a_j z^j: ok
```

Confidence: very high.
