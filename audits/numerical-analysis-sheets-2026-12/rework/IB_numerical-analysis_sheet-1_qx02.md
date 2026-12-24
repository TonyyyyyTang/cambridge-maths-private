Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-1/qx02

transcription: ok. Compared word for word with printed question 2 on page 1 of the archived PDF. The head of the sheet prints no conventions.

## Solution

"Cubic polynomial" means p in P_3 (degree at most 3), so p'''' = 0. The interpolation conditions are p(0)=f(0), p'(0)=f'(0), p(1)=f(1), p'(1)=f'(1). Write w(t) = t^2 (t-1)^2. Then w is a monic quartic, so w'''' = 24, and w, w' vanish at 0 and 1.

**Case x = 0 or x = 1.** Both sides are 0 (the left by interpolation, the right because w(x)=0), so every xi in [0,1] works.

**Case 0 < x < 1.** Here w(x) > 0, so we may define

  lambda = (f(x) - p(x)) / w(x),  g(t) = f(t) - p(t) - lambda w(t), t in [0,1].

g is in C^4[0,1], because f is and p, w are polynomials. It satisfies

- g(0) = g(1) = 0 and g(x) = 0 (choice of lambda);
- g'(0) = g'(1) = 0.

Apply Rolle repeatedly. At each stage the function is continuous on the closed interval and differentiable inside it, since g is C^4.

1. g vanishes at 0 < x < 1, so g' vanishes at some alpha in (0,x) and some beta in (x,1). With the endpoints, g' has four distinct zeros 0 < alpha < beta < 1.
2. g'' has at least three distinct zeros, one in each of (0,alpha), (alpha,beta), (beta,1).
3. g''' has at least two distinct zeros, strictly between consecutive zeros of g''.
4. g'''' has a zero xi strictly between those two, so xi is in (0,1).

Hence 0 = g''''(xi) = f''''(xi) - 0 - 24 lambda, so lambda = f''''(xi)/24, and

  f(x) - p(x) = lambda w(x) = (1/24) x^2 (x-1)^2 f''''(xi).  QED

**Boundary checks.** Using g'(0)=g'(1)=0 is essential: the three zeros of g alone would reach only g''. The constant 1/24 is right: f = t^4 has error exactly w.

## Final answer

The formula holds for every x in [0,1]; xi is arbitrary at x=0,1 and can be taken in (0,1) otherwise.

## Check output (IB_numerical-analysis_sheet-1_qx02_check.py)

```
w'''' = 24, w and w' vanish at 0 and 1: ok
f=t^4: error equals t^2(t-1)^2 exactly: ok
f=exp(3*t): 24(f-p)/w in [324.39,578.06] within f'''' range [81,1626.9]: ok
f=sin(7*t): 24(f-p)/w in [-766.64,413.33] within f'''' range [-2401,2401]: ok
f=1/(t + 1): 24(f-p)/w in [3.0038,5.985] within f'''' range [0.75,24]: ok
f=t**7 - 3*t**5: 24(f-p)/w in [-48,23.581] within f'''' range [-90.711,480]: ok
f=cos(20*t): 24(f-p)/w in [-5358.3,-565.89] within f'''' range [-1.5999e+05,1.6e+05]: ok
```

The range test samples a grid of 401 points; it supplements the proof and does not replace it.

Confidence: very high.
