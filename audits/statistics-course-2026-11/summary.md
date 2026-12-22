# IB Statistics: whole-course audit, 2026-12-22

Claude Opus 5.6 auditing Codex (GPT) solutions, blind. Seed 20261209, 27 of 131 units.

| Measure | Rate |
|---|---|
| Substantive errors | 0/27 |
| Transcription errors | 0/27 |
| Minor issues | 4/27 |
| Of these, a step the question asks for is not carried out | 4/27 |

No full-course review is triggered. Repairs are pending; `report.yaml` has a drop-in fix for each question below.

## Questions to repair

- `IB/2004/P4/q9H` (requested step missing): All results are right: the estimator, both sampling laws, independence, the t_{n-1} null law, the two-sided critical region and the excluded cases (all x_i = 0, n = 1). Two steps are only narrated.
- `IB/2006/P1/q18C` (requested step missing): The question asks to "explain, with justification, how a sufficient statistic may be found" in the discrete case. solution.tex gives only: "In the discrete case a factorization $f(x\mid\theta)=g(T(x),\theta)h(x)$ suffices since conditioning on a fibre cancels $g$; conversely the conditional mass times the marginal probability of $T(x)$ gives such a factorization whenever $T$ is sufficient." Both statements are true, 
- `IB/2022/P2/q6H` (requested step missing): Part (a) asks to "show that the maximum likelihood estimator coincides with one of the samples". The stored solution correctly proves that with the strict indicator the supremum is not attained, but then the requested result is only narrated:   "The supremum is the largest right-hand limit at one of the order statistics, attained as a limit from above."   "If the indicator were $1_{\{x\le\theta\}}$, ... the right-han
- `IB/2023/P3/q18H` (requested step missing): All results and the argument are right: the likelihood ratio and its monotonicity, the logistic tail, c = log((1-alpha)/alpha), the size over theta <= 0, and the passage from the simple to the composite hypotheses. One requested item is missing.
