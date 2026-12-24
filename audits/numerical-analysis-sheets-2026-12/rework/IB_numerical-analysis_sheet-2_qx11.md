Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/numerical-analysis/sheet-2/qx11

transcription: ok. Compared with page 2 of sheet-2.pdf, question 11: every coefficient, sign, index, superscript P/C and the factor 6/17 match. The sheet has no head-of-sheet conventions beyond the title block (page 1 checked).

## Solution
Write t = t_{n+2} and let y be the exact solution, y in C^5 near t. A method sum a_m y_{n+m} = h sum b_m f_{n+m} has order p if substituting the exact solution leaves a defect O(h^{p+1}) for every smooth y; it is exactly order p if the h^{p+1} coefficient is not zero.

Taylor about t (offsets -2, -1, 0, 1 in units of h for n, n+1, n+2, n+3). The coefficient of h^k y^{(k)}(t)/k! in each defect is as follows.

Predictor defect: y(t+h) + (1/2)y(t-2h) - 3y(t-h) + (3/2)y(t) - 3h y'(t)
- k=0: 1 + 1/2 - 3 + 3/2 = 0
- k=1: 1 - 1 + 3 - 3 = 0
- k=2: 1 + 2 - 3 = 0
- k=3: 1 - 4 + 3 = 0
- k=4: 1 + 8 - 3 = 6, so the term is 6/24 = 1/4.

So the defect is (1/4) h^4 y''''(t) + O(h^5): order exactly 3.

Corrector defect times 11: 11y(t+h) - 2y(t-2h) + 9y(t-h) - 18y(t) - 6h y'(t+h)
- k=0: 11 - 2 + 9 - 18 = 0
- k=1: 11 + 4 - 9 - 6 = 0
- k=2: 11 - 8 + 9 - 12 = 0
- k=3: 11 + 16 - 9 - 18 = 0
- k=4: 11 - 32 + 9 - 24 = -36, so the term is -36/24 = -3/2, and dividing by 11 gives -3/22.

So the defect is -(3/22) h^4 y''''(t) + O(h^5): order exactly 3.

Milne's device. Make the usual localising assumption: y_n, y_{n+1}, y_{n+2} are exact. The predictor is explicit, so
  y(t_{n+3}) - y^P = (1/4) h^4 y'''' + O(h^5).
The corrector is implicit. Its true error e = y(t_{n+3}) - y^C satisfies
  e = -(3/22) h^4 y'''' + (6/11) h [f(t_{n+3}, y(t_{n+3})) - f(t_{n+3}, y^C)] + O(h^5).
With f Lipschitz (constant L) the bracket is at most L|e|, so |e|(1 - 6hL/11) = O(h^4); hence e = O(h^4), the bracket term is O(h^5), and
  y(t_{n+3}) - y^C = -(3/22) h^4 y'''' + O(h^5).
(If f in the corrector is evaluated at y^P instead, the same holds because y(t_{n+3}) - y^P = O(h^4).)

Subtract: y^P - y^C = -(1/4 + 3/22) h^4 y'''' + O(h^5) = -(17/44) h^4 y'''' + O(h^5).
So h^4 y'''' = -(44/17)(y^P - y^C) + O(h^5), and
  y(t_{n+3}) - y^C = (3/22)(44/17)(y^P - y^C) + O(h^5) = (6/17)(y^P - y^C) + O(h^5).
Dropping O(h^5), the estimate is |y(t_{n+3}) - y^C| ~ (6/17)|y^P - y^C|. QED

Remark (not asked). rho_P = (w-1)(w^2 + 5w/2 - 1/2) has a root near -2.686, so the predictor alone fails the root condition and does not converge. It is used only for one step from corrected values. rho_C = (w-1)(11w^2-7w+2)/11 has other roots of modulus sqrt(2/11) < 1. "Third order" here is a statement about the local defect.

## Final answers
Error constants 1/4 (predictor) and -3/22 (corrector); both order exactly 3; estimate (6/17)|y^P - y^C|.

## Check output
```
P ['0', '0', '0', '0', '1/4', '2/5']
C ['0', '0', '0', '0', '-3/22', '-27/110']
ratio -6/17
rho_P (w - 1)*(2*w**2 + 5*w - 1)/2 [1.00000, -2.68614, 0.186141]
rho_C (w - 1)*(11*w**2 - 7*w + 2) [1.00000, 0.426401, 0.426401]
h 0.01 errP/h^4y4 0.25201601 errC/h^4y4 -0.13551189 err/|P-C| 0.34968293 PECE 0.35631235
h 0.001 errP/h^4y4 0.25020495 errC/h^4y4 -0.13627972 err/|P-C| 0.35261352 PECE 0.35327674
h 0.0001 errP/h^4y4 0.25002053 errC/h^4y4 -0.13635526 err/|P-C| 0.35290839 PECE 0.35297472
h 1.0e-5 errP/h^4y4 0.25000205 errC/h^4y4 -0.1363628 err/|P-C| 0.3529379 PECE 0.35294453
targets 1/4, -3/22 = -0.13636364 , 6/17 = 0.35294118
```
(The numerical test solves y' = -2ty^2 with exact back values; the ratio tends to 6/17.)

Confidence: very high.
