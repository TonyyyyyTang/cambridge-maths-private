# Whole-course 20% audit: IB Variational Principles

- **Auditors:** fresh Claude Opus 5.5 subagents, two units each, in new contexts (11 batches). Three batches were interrupted when the main process exited on 2026-12-13. They were rerun from scratch by new auditors, and the partial files of the one interrupted batch that had started writing were set aside unused.
- **Dates:** sample drawn 2026-12-13, last verdict 2026-12-14. **Seed:** `20261213`. **Sample:** 22 of 105 `ai-draft` units (21.0%). That is 17 of the 83 Tripos units and 5 of the 22 historical Methods example-sheet units that also list Variational Principles, each stratum rounded up.
- **Who wrote the sampled solutions:** the solver is read from the commit that first gave each `solution.tex` real content. The earlier 83-byte "No solution yet" stubs don't count. Codex (GPT) wrote 13 and Claude Opus 5.5 wrote 9, on 2026-12-10. The audit is cross-model for the first group and same-model for the second.
- **Blindness:** each auditor read only its packet (exact question text and source locators) and the rendered source page. It wrote and froze its reworks before opening the stored `solution.tex`, `check.py` or `comparison.md`. All 11 auditors reported no exposure beyond seeing other auditors' file names in a directory listing.

## Results

| Measure | All (n = 22) | Codex solutions (n = 13) | Claude solutions (n = 9) |
|---|---:|---:|---:|
| Substantive errors | **0 / 22** | 0 / 13 | 0 / 9 |
| Transcription errors | **0 / 22** | 0 / 13 | 0 / 9 |
| Minor issues | 9 / 22 | 9 / 13 | 0 / 9 |
| Agree | 13 / 22 | 4 / 13 | 9 / 9 |

By stratum, the minor issues are in 4 of the 5 sheet units and 5 of the 17 Tripos units. All 22 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered.

The pattern matches the Optimisation and Complex Analysis audits. Same-model auditing found nothing to mark down in Claude-written solutions, while 9 of the 13 Codex-written units (69%) were too terse. In every minor finding, a central step the question asks for was asserted rather than shown: an Euler–Lagrange derivation, an integration by parts with its boundary term, the fundamental lemma or a Lagrange-multiplier step. The 0/9 for Claude-written solutions is weak evidence about presentation, because the auditor and the solver are the same model.

## Minor findings and repairs

All nine were repaired on 2026-12-14 by Claude Opus 5.5 repair subagents for the main agent. Every finding was judged valid and no mathematical result changed, so the rate stays at 0 substantive. In each unit, `check.py` was extended to test the newly written steps and passes. The independent-check hashes were updated, and the affected papers and Methods sheets 3–4 were rebuilt.

1. `IB/methods/sheet-3/qx13` (Rayleigh quotient): the multiplier step and the fundamental lemma were unproved, and the higher eigenvalues were called "generally" saddle values. Now λ = Q[y] is proved with a rescaled family, the lemma is proved, and every eigenvalue from the second on is shown to be a saddle by the exact identity Q[y_k+εη] − λ_k = ε²(N[η] − λ_k D[η])/D[y_k+εη].
2. `IB/methods/sheet-4/qx20` (Fermat's principle): the Euler–Lagrange equation was asserted, and nothing showed a ray is a graph y(x). Both are now derived, the second from the conserved quantity √(1−ky) cos ψ.
3. `IB/methods/sheet-4/qx21` (catenary): (y−y₀)y″ = 1+y′² was asserted, x₀ = 0 was unexplained, and an unused L clashed with the half-length L. All three are fixed.
4. `IB/methods/sheet-4/qx23` (electrostatic energy): the integration by parts, the fundamental lemma, the s² factor and strictness were all missing. The exact expansion now shows a strict minimum and uniqueness.
5. `IB/2009/P3/q15A`: the boundary term, the identity (r²φ′)′ = r(rφ)″ and positivity of the second variation were asserted. The 2D functional used the prefactor π where the question prints 2π. All are now written out, with 2π from the area element.
6. `IB/2008/P2/q5D`: the Lagrangian, the h-equation, ∇g ≠ 0 and the algebra to h = 2r were missing, and the method's geometric justification was absent. All are added, and V_max = A^{3/2}/(3√(6π)) is simplified. The printed heading of this question is "Methods"; that is a cataloguing point only, and no change was made.
7. `IB/2002/P4/q11A`: the requested derivation was one sentence. Now both integrations by parts and all boundary terms are shown, the fundamental lemma is proved, and both integrations are carried out explicitly.
8. `IB/2005/P2/q15E`: rr″ = 1+r′², the step to the cosh form and z₀ = 0 were asserted. All are derived, and the uniqueness of A = coth A is proved.
9. `IB/2003/P3/q2D`: the arc length was not derived, and the functional was never minimised; only the cone's development was used. Now the metric and the first integral r²/L = k are derived, and the spurious constant solution r = k is excluded. The development is kept as the proof of global minimality.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`. Repair records are in each unit's `comparison.md` ("Course-audit repair, 2026-12-14") and `audit.md`. The prior texts are in `history/2026-12-14-before-course-audit-repair.*`.
