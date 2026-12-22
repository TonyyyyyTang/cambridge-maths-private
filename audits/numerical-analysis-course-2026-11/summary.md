# IB Numerical Analysis: whole-course audit, 2026-12-22

Claude Opus 5.6 auditing Codex (GPT) solutions, blind. Seed 20261208, 24 of 119 units.

| Measure | Rate |
|---|---|
| Substantive errors | 0/24 |
| Transcription errors | 0/24 |
| Minor issues | 4/24 |
| Of these, a step the question asks for is not carried out | 2/24 |

No full-course review is triggered. Repairs are pending; `report.yaml` has a drop-in fix for each question below.

## Questions to repair

- `IB/2012/P1/q18D` (requested step missing): The determination of a is correct and complete: D = 1-z/2+a^2z^2, R = N/D and |D|^2-|N|^2 = -2 Re z (1+a^2|z|^2) were all rederived and checked symbolically, and all real a give A-stability.
- `IB/2018/P3/q19D` (requested step missing): All results are right, but two things the question explicitly asks to be shown are only stated. 1. "For $k\ge1$, integrate the proposed integral by parts in $\theta$, taking $f^{(k+1)}$ as the derivative. Its value is the analogous remainder of order $k-1$ minus $(x-a)^kf^{(k)}(a)/k!$." The question says "Use integration by parts to show that ...". The integration by parts is described and its outcome quoted, but it 
- `IB/2010/P4/q8C`: Borderline between agree and minor. All formulas and the final cubic are right; the gap is in the set-up of the induction. Quoted step: "Inductively the two lower interpolants each have degree at most $k-1$ ... At any shared node the two values coincide with $f$". The statement being proved by induction is never written down. The claim in the question, taken at k-1, concerns only I_{0,1,...,k-1}. The recurrence also 
- `IB/2016/P1/q18D`: Parts (b), (c) and (d) are right. The Taylor coefficients, the four moment equations, the sigma_i, the factorisation of rho and the range -2 < theta <= 0 (with both endpoints) were rederived; the coefficients were also solved symbolically.
