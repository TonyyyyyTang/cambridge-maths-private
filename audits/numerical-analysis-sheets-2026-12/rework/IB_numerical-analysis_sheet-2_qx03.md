Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-2/qx03

transcription: ok (compared with sheet-2.pdf page 1, question 3, at 150 and 300 dpi; the bold **b**_m is as printed; no head-of-sheet conventions apply).

## Solution
Take s = 3:  y_{n+3} = y_{n+2} + h(b_0 f_n + b_1 f_{n+1} + b_2 f_{n+2}), the b_m being scalars (the bold type on the sheet has no significance).

Order 3 means that y(t_{n+3}) - y(t_{n+2}) - h sum_m b_m y'(t_{n+m}) = O(h^4) for every sufficiently smooth y. Expand about t_n:

- y(t_n+3h) - y(t_n+2h) = sum_{k=1}^{3} (3^k - 2^k) h^k y^{(k)}(t_n)/k! + O(h^4),
- h sum_m b_m y'(t_n+mh) = sum_{k=1}^{3} [k sum_m b_m m^{k-1}] h^k y^{(k)}(t_n)/k! + O(h^4)   (0^0 = 1).

Since y'(t_n), y''(t_n), y'''(t_n) can be chosen arbitrarily, order >= 3 holds iff

- k=1: b_0 + b_1 + b_2 = 1
- k=2: 2(b_1 + 2 b_2) = 5
- k=3: 3(b_1 + 4 b_2) = 19

From the last two: 2 b_2 = 19/3 - 5/2 = 23/6, so b_2 = 23/12; b_1 = 5/2 - 23/6 = -4/3; b_0 = 1 - 23/12 + 16/12 = 5/12. The solution is unique, so these are the coefficients.

Order is exactly 3: the h^4 y''''  coefficient of the error is [3^4 - 2^4 - 4(b_1 + 8 b_2)]/24 = (65 - 56)/24 = 3/8, non-zero.

Second derivation: b_m = int_2^3 l_m(x) dx with l_m the Lagrange cardinal polynomials on 0,1,2. This gives the same values (check script).

## Final answer
b_0 = 5/12, b_1 = -4/3 (= -16/12), b_2 = 23/12, i.e.
y_{n+3} = y_{n+2} + (h/12)[23 f_{n+2} - 16 f_{n+1} + 5 f_n].

## Check output
```
order conditions: {b0: 5/12, b1: -4/3, b2: 23/12}
Lagrange integrals: [5/12, -4/3, 23/12]
error constant: 3/8
observed orders: [3.141, 3.075, 3.039]
ALL OK
```

## Confidence
Very high.
