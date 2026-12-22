Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx80

Transcription: compared with question 14 on page 2 of the archived PDF; ok. "Every open subset" has to be read as "every non-empty open subset", since no set meets the empty set.

## Solution

**R.** Take X = Q. It is countable. A non-empty open U contains an interval (c,d) with c < d. Choose an integer q > 1/(d-c) and put p = floor(qc)+1. Then qc < p <= qc+1 < qd, so p/q is in (c,d), hence in U.

**C([0,1]).** For n >= 1 let D_n be the set of continuous functions p on [0,1] that are affine on each [k/n,(k+1)/n], 0 <= k < n, with p(k/n) rational for 0 <= k <= n. Such a p is determined by its n+1 values at the nodes, and any values are allowed, so D_n is in bijection with Q^{n+1} and is countable. So D, the union of the D_n, is countable.

D is dense. A non-empty open set contains a ball B(f,eps), so it is enough to find p in D with ||f-p||_oo < eps. As f is continuous on the closed bounded interval [0,1], it is uniformly continuous: there is delta > 0 with |f(x)-f(y)| < eps/3 whenever |x-y| < delta. Choose n > 1/delta and rationals q_k with |q_k - f(k/n)| < eps/3, and let p in D_n have p(k/n) = q_k.

Let x be in [k/n,(k+1)/n], x = ((1-t)k + t(k+1))/n with 0 <= t <= 1. Then p(x) = (1-t)q_k + t q_{k+1}. Both nodes are within 1/n < delta of x, so |q_j - f(x)| <= |q_j - f(j/n)| + |f(j/n) - f(x)| < 2eps/3 for j = k, k+1. Hence

|p(x)-f(x)| <= (1-t)|q_k-f(x)| + t|q_{k+1}-f(x)| < 2eps/3.

So ||p-f||_oo <= 2eps/3 < eps.

**l_oo.** No. For each subset S of N let 1_S in l_oo be its indicator sequence. If S and T differ, ||1_S - 1_T|| = 1, so the balls B(1_S,1/2) are pairwise disjoint: a common point z would give 1 <= ||1_S-z|| + ||z-1_T|| < 1.

Let E be a dense subset of l_oo. Each ball B(1_S,1/2) is open and non-empty, so contains some e_S in E; by disjointness S -> e_S is injective from the power set of N into E. The power set of N is uncountable: if S_1,S_2,... listed all its members, {n : n not in S_n} would differ from every S_n. So E is uncountable.

## Final answers
- X = Q.
- C([0,1]): the piecewise linear functions with nodes k/n and rational values at the nodes (all n >= 1).
- l_oo: no countable dense subset exists.

## Check output

```
PASS rational density, 2*eps/3 interpolation bound, 0-1 sequences 1-separated
```

## Confidence and exposure
Confidence: high. Exposure: none.
