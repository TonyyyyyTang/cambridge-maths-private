# IB Linear Algebra: whole-course audit, 2026-12-22

Claude Opus 5.6 auditing Codex (GPT) solutions, blind. Seed 20261204, 49 of 240 units.

| Measure | Rate |
|---|---|
| Substantive errors | 0/49 |
| Transcription errors | 0/49 |
| Minor issues | 9/49 |
| Of these, a step the question asks for is not carried out | 4/49 |

No full-course review is triggered. Repairs are pending; `report.yaml` has a drop-in fix for each question below.

## Questions to repair

- `IB/2006/P1/q1H` (requested step missing): All results are right and the example is correct, but the first instruction, "Define what is meant by the minimal polynomial", is not carried out as a definition.
- `IB/2008/P2/q1E` (requested step missing): All statements are true and the route is right, but two of the three requested proofs are asserted or only described.
- `IB/2015/P4/q10E` (requested step missing): All results are right: dim W = 3, the matrix, (i) 12 and (ii) 23. The first requested proof is only asserted.
- `IB/2025/P4/q8F` (requested step missing): Every result is right and no step is false. The proof of the law, the isotropic subspace bound and the formula for (l^2,s^2) are valid. The gaps are in things the question asks to be stated or deduced.
- `IB/2005/P1/q9C`: The result and the route are right, and the proof of the dimension formula is complete. In the deduction the one step where the rank of A enters is not stated.
- `IB/2008/P2/q10E`: All results are true and the route is sound, but the proof that det(AB) = det(A)det(B) rests on facts that are not established.
- `IB/2012/P2/q10F`: All results are right, including the exact condition, and part (ii) is complete. One step in (i) has no justification.
- `IB/2022/P1/q8F`: The construction and the block are right (checked by hand and numerically, with repeated and zero eigenvalues). The gap is in the proof that R is orthogonal, in (b)(ii). 1. Quote: "Add a real orthonormal basis of the real kernel, whose complexification is the complex kernel. The paired nonzero eigenspaces and kernel exhaust the complex dimension, so these real vectors form a basis of $\mathbb R^n$. Its column matrix 
- `IB/2022/P2/q8F`: Last part, first sentence: "For the last part there are both positive and negative basis directions in the normal form." This is true, but it is asserted with no reason, and the hypotheses q(v_1)>0 and q(v_2)<0 are never mentioned. It is the only place where they are needed: the list uses e_1 and h_1, so it requires p>=1 and m>=1. The missing reason is one line: if p=0 the normal form gives q<=0 everywhere, contradic
