Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/complex-methods/sheet-3/qx19

transcription: ok. Compared word for word with 2014-15 sheet 3, printed page 2, question 14. The printed misprint "transfrom" is preserved. No Laplace convention is printed on this sheet; F(s) = int_0^oo e^{-st} f(t) dt is used.

## Hypotheses (the question gives none)
f continuous on (0,oo) with f' piecewise continuous there, and for some s0 > 0 M := int_0^oo e^{-s0 t}|f'(t)| dt < oo (true e.g. if f' is piecewise continuous on [0,oo) and of exponential order). s is real.

## Proof
1. f(0+) exists: int_0^1 |f'| <= e^{s0} M < oo, so f(t) = f(1) - int_t^1 f' has a finite limit as t -> 0+. Then f(t) = f(0+) + int_0^t f'.
2. Growth: |f(t)| <= |f(0+)| + e^{s0 t} int_0^t e^{-s0 u}|f'(u)| du <= |f(0+)| + M e^{s0 t}. Hence for s > s0, F(s) converges and e^{-st} f(t) -> 0 as t -> oo.
3. Parts on [eps,T], then eps -> 0+, T -> oo: for s > s0
   L{f'}(s) = [e^{-st} f]_{0+}^{oo} + s int_0^oo e^{-st} f dt = sF(s) - f(0+).
4. L{f'}(s) -> 0 as s -> oo: given eta > 0 choose delta > 0 with int_0^delta e^{-s0 t}|f'| dt < eta/2. For s > s0
   |L{f'}(s)| <= int_0^delta e^{-s0 t}|f'| + e^{-(s-s0) delta} int_delta^oo e^{-s0 t}|f'| < eta/2 + M e^{-(s-s0)delta} < eta for s large.
   (If |f'| <= K e^{at}, simply |L{f'}| <= K/(s-a) -> 0.)
5. Therefore lim_{s->oo} sF(s) = f(0+) = lim_{t->0+} f(t). QED

## Remarks (points a correct answer must respect)
- A bare exchange of limit and integral without a bound is a gap; so is dropping the boundary term at infinity without a growth condition.
- t -> 0 means t -> 0+. If f = H(t)f, its derivative has a delta at 0; the ordinary derivative on t > 0 is what is transformed.
- Some hypothesis is needed: f = sin(1/t) has no limit at 0+, yet sF(s) = int_0^oo e^{-u} sin(s/u) du -> 0 (Riemann-Lebesgue).

Final answer: L{f'} = sF(s) - f(0+), L{f'} -> 0 as s -> oo, hence f(0+) = lim sF(s).

## Check output
```
cos(3*t) | f(0+) = 1 | lim sF = 1 | L{f'}-(sF-f(0+)) ~ 0
(t + 5)*exp(2*t) | f(0+) = 5 | lim sF = 5 | L{f'}-(sF-f(0+)) ~ 0
sqrt(t) + 1 | f(0+) = 1 | lim sF = 1 | L{f'}-(sF-f(0+)) ~ 0
t**2*exp(-t) | f(0+) = 0 | lim sF = 0 | L{f'}-(sF-f(0+)) ~ 0
-7 + exp(-t)*sin(t) | f(0+) = -7 | lim sF = -7 | L{f'}-(sF-f(0+)) ~ 0
sin(1/t): s = 1  sF(s) = 0.43961582
sin(1/t): s = 10  sF(s) = -0.031076751
sin(1/t): s = 100  sF(s) = 3.8124855e-6
ALL CHECKS PASS
```

Confidence: high (>99%).
