# IB Analysis II: whole-course audit, 2026-12-22

Claude Opus 5.6 auditing Codex (GPT) solutions, blind. Seed 20261203, 59 of 292 units.

| Measure | Rate |
|---|---|
| Substantive errors | 0/59 |
| Transcription errors | 0/59 |
| Minor issues | 4/59 |
| Of these, a step the question asks for is not carried out | 3/59 |

No full-course review is triggered. Repairs are pending; `report.yaml` has a drop-in fix for each question below.

## Questions to repair

- `IB/2009/P2/q3E` (requested step missing): The question says "State and prove the contraction mapping theorem". The stored solution gives the hypotheses, "Let $(X,d)$ be a nonempty complete metric space and $T:X\to X$ satisfy $d(Tu,Tv)\le qd(u,v)$ for some $0\le q<1$." and goes straight into the proof ("For any $x_0$, take $x_{j+1}=Tx_j$."). The conclusion of the theorem, that T has exactly one fixed point in X, is never stated, either before or after the pro
- `IB/2009/P3/q13E` (requested step missing): The question says "State and prove the chain rule". The stored solution never states it. It starts straight on the proof, "If $g$ is differentiable at $f(x)$ with derivative $B$, write $k=f(x+h)-f(x)=Ah+o(\|h\|)=O(\|h\|)$." and ends with "This proves the chain rule for composable finite-dimensional maps." The hypothesis that f is differentiable at x is only carried over from the definition, and the conclusion (g o f 
- `IB/2010/P3/q12G` (requested step missing): The question asks for a proof of the Chain Rule. After the expansion of k the stored proof ends: "Substitution in the first expansion and boundedness of $L$ give the result, taking the remainder at $k=0$ to be zero." This describes the concluding calculation instead of doing it. The composite expansion is never written, and the decisive estimate, that the remainder o(||k||) of f is o(||h||) because k -> 0 and ||k|| =
- `IB/2023/P3/q11G`: The question asks for a statement of the inverse function theorem. The stored statement is: "a continuously differentiable map between open subsets of equal-dimensional Euclidean spaces, with an invertible derivative at a point, has a continuously differentiable local inverse there." The conclusion is left in the undefined phrase "local inverse". It should say that there are open sets V containing a and W containing 
