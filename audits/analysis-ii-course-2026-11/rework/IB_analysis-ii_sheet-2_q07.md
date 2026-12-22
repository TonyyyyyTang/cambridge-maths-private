Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/q07

Transcription: compared with question 4 on page 1 of the archived PDF; ok. From the same page: ||f||_1 = int_0^1 |f| (Q2), and l_oo is the bounded real sequences with the sup norm.

## Solution

Two general facts, for a normed space X.

(A) A linear subspace Y different from X is not open. Take v in X \ Y. Then v is not 0 and, for every r > 0, (r/(2||v||)) v lies in B(0,r) but not in Y, although 0 is in Y.

(B) If phi: X -> R is linear with |phi(x)| <= C||x|| for all x, then phi is continuous, so ker phi = phi^{-1}({0}) is closed.

**(i) {0}.** Closed: if x is not 0, B(x,||x||) does not contain 0. Open if and only if X = {0}: if X is not {0} then {0} is a proper subspace, so (A) applies; if X = {0} it is the whole space.

**(ii) X.** Open and closed: every ball lies in X, and the complement is empty.

**(iii) c_00 in l_oo.** Not open by (A), since (1,1,1,...) is in l_oo and not in the set. Not closed: x^(N) = (1,1/2,...,1/N,0,0,...) is in the set and x = (1/n) is in l_oo with ||x - x^(N)|| = 1/(N+1) -> 0, but x has no zero term. Neither.

**(iv) c_0 in l_oo.** Not open by (A), with (1,1,1,...). Closed: let x^(k) be in c_0 with x^(k) -> x in l_oo. Given eps > 0 choose k with ||x-x^(k)|| < eps/2, then M with |x^(k)_n| < eps/2 for n > M. Then |x_n| < eps for n > M, so x is in c_0.

For (v)-(viii) each set is a proper linear subspace, since the constant function 1 is not in it. So none is open, by (A).

**(v)** Closed by (B): phi(f) = f(1/2), |phi(f)| <= ||f||_oo.

**(vi)** Closed by (B): phi(f) = int_0^1 f, |phi(f)| <= int_0^1 |f| <= ||f||_oo.

**(vii)** Not closed. For n >= 2 let f_n(t) = min(1, n|t-1/2|). It is continuous and f_n(1/2) = 0. The function 1 - f_n is a triangle of height 1 on [1/2-1/n, 1/2+1/n], so ||1 - f_n||_1 = 1/n -> 0. So f_n -> 1 in this norm, but 1 is not in the set. Neither open nor closed.

**(viii)** Closed by (B): |int_0^1 f| <= int_0^1 |f| = ||f||_1.

## Final answers

| set | open | closed |
|---|---|---|
| (i) | no, unless X = {0} | yes |
| (ii) | yes | yes |
| (iii) | no | no |
| (iv) | no | yes |
| (v) | no | yes |
| (vi) | no | yes |
| (vii) | no | no |
| (viii) | no | yes |

## Check output

```
PASS witnesses for (iii),(v)-(viii): truncation tail 1/(N+1), notch distance 1/n, constant e, integral bounds
```

## Confidence and exposure
Confidence: high. Exposure: none.
