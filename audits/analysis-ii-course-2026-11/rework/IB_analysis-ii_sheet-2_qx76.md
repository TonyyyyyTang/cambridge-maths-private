Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx76

Transcription: compared with the print (2007-08 sheet-2.pdf p.2, question 15); ok. (The printed number 15 after the superscript + is given in the locator, not in the text.)

## Solution

Let ||.|| be any norm on V. We construct a Cauchy sequence in V which has no limit in V.

**Set-up.** Let V_0 = {0} and V_n = span(e_1,...,e_n). Every element of V is a finite combination of the e_i, so V is the union of the increasing sequence V_0, V_1, V_2, .... The e_i form a basis, so they are linearly independent (this is the uniqueness of expressions), and e_{n+1} is not in V_n for n >= 0.

*V_n is closed in V.* V_n is finite-dimensional. All norms on a finite-dimensional real vector space are Lipschitz equivalent, and R^n is complete, so V_n is complete in the restriction of ||.||. If v_j in V_n and v_j -> v in V, then (v_j) is Cauchy, so it converges to some point of V_n, and by uniqueness of limits v is in V_n.

*Distances.* Let d_n = inf{ ||e_{n+1} - v|| : v in V_n } for n >= 0. Since e_{n+1} is not in the closed set V_n, some ball about e_{n+1} misses V_n, so d_n > 0. For lambda > 0, scaling V_n by lambda shows

||lambda e_{n+1} - v|| >= lambda d_n for all v in V_n.   (1)

**Choice of coefficients.** Choose lambda_1, lambda_2, ... > 0 recursively so that

lambda_k ||e_k|| <= 2^{-k} and lambda_k ||e_k|| <= 2^{-k} lambda_{n+1} d_n for every n >= 0 with n + 2 <= k.   (2)

For each k this is a finite set of conditions with positive right-hand sides involving only lambda_1,...,lambda_{k-1}, and ||e_k|| > 0, so a positive lambda_k exists.

Let s_N = sum_{k=1}^N lambda_k e_k. For M > N, ||s_M - s_N|| <= sum_{k>N} 2^{-k} = 2^{-N}, so (s_N) is Cauchy.

**No limit in V.** Suppose s_N -> x in V. Then x is in V_n for some n >= 1. For N >= n + 2,

s_N - x = lambda_{n+1} e_{n+1} - (x - s_n) + sum_{k=n+2}^N lambda_k e_k,

and x - s_n is in V_n. By (1), (2) and the triangle inequality,

||s_N - x|| >= lambda_{n+1} d_n - sum_{k=n+2}^N lambda_k ||e_k||
           >= lambda_{n+1} d_n (1 - sum_{k>=n+2} 2^{-k})
           >= (1/2) lambda_{n+1} d_n > 0,

because sum_{k>=n+2} 2^{-k} = 2^{-(n+1)} <= 1/2. The lower bound does not depend on N, contradicting s_N -> x.

So (s_N) is a Cauchy sequence with no limit in V, and the norm is incomplete. As the norm was arbitrary, every norm on V is incomplete.

**Cross-check by a second route (Baire).** If V were complete, then V, a non-empty complete metric space, would be a countable union of the closed sets V_n, so some V_n would contain a ball B(v,r) with r > 0. As V_n is a subspace containing v, it would contain B(0,r), hence by scaling all of V, contradicting that e_{n+1} is not in V_n. This agrees.

## Final answers

- Proof question; the statement is proved for every norm. Witness: s_N = sum_{k<=N} lambda_k e_k with lambda_k > 0 chosen by (2); it is Cauchy and stays at distance >= lambda_{n+1} d_n / 2 from every point of V_n for N > n.

The check runs the construction for V = real polynomials with the L^2[0,1] norm and e_k = x^{k-1}; it illustrates the construction and does not replace the proof.

## Check output

```
PASS IB/analysis-ii/sheet-2/qx76: partial sums stay a fixed distance from every V_m tested (m<=7)
```

## Confidence and exposure

Confidence: high. Exposure: none.
