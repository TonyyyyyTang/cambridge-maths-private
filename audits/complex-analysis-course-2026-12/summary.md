# Whole-course 20% audit: IB Complex Analysis

- **Auditors:** fresh Claude Opus 5.5 subagents, two units each, in new contexts (13 auditors).
- **Date:** 2026-12-13. **Seed:** `20261213`. **Sample:** 25 of 123 `ai-draft` Tripos units (20.3%). The population includes the Complex Methods questions that also list Complex Analysis. There are no Complex Analysis example-sheet units yet.
- **Who wrote the sampled solutions** (from the commit that first recorded each unit `ai-draft`): Codex (GPT) wrote 12, recorded by 2026-11-22; Claude Opus 5.5 wrote 13, on 2026-12-11. The audit is cross-model for the first group and same-model for the second.
- **Blindness:** each auditor read only its packet (exact question text and source locators) and the rendered source page. It wrote and froze its reworks before opening the stored `solution.tex`, `check.py` or `comparison.md`. All 13 auditors reported no exposure.

## Results

| Measure | All (n = 25) | Codex solutions (n = 12) | Claude solutions (n = 13) |
|---|---:|---:|---:|
| Substantive errors | **0 / 25** | 0 / 12 | 0 / 13 |
| Transcription errors | **0 / 25** | 0 / 12 | 0 / 13 |
| Minor issues | 4 / 25 | 4 / 12 | 0 / 13 |
| Agree | 21 / 25 | 8 / 12 | 13 / 13 |

All 25 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered.

As in the Optimisation audit, the same-model half found no minor issues, while the cross-model half found minor issues in a third of units. The 0/13 for Claude-written solutions is therefore weak evidence about presentation. A cross-model audit of the Claude-written Complex Analysis units should be queued for Antigravity.

## Minor findings, all repaired 2026-12-13

Repaired by Claude Opus 5.5 subagents for the main agent. The old text is in `history/2026-12-13-before-course-audit-repair.*`; each repair is recorded in the unit's `comparison.md` and `audit.md`. No mathematical result changed.

1. `IB/2009/P1/q3D`: v was never written as a formula, although the question says "find v"; the Cauchy–Riemann derivation did not say why the two directional limits both equal f′. Now v = −e^{−x} sin y + C is derived and stated, and both points are justified.
2. `IB/2024/P1/q3B`: the claim that sinh πz vanishes only at z = ik was unproved; the failure of conformality at the critical points was not shown; one sentence was unclear; the final image was not stated as one answer. All fixed, including |sinh πz|² = sinh²πx + sin²πy and the doubling of angles at z = ik.
3. `IB/2005/P1/q13F`: none of the three steps checked where it maps, and the composite map was never written out. Each step's image is now proved, and g(z) = −z + (z+1)√((z−1)/(z+1)) with inverse z = −(w + 1/w)/2 is stated.
4. `IB/2010/P1/q13A`: the question says "Justify your steps carefully", but (b) skipped the residue algebra and the arc estimates, and used differentiation under the integral sign. Part (b) now uses the indented upper semicircle for z^{1/2} log z/(1+z²) with all estimates written out, the same contour as the auditor's blind rework. The original first and blind derivations used the old route, so the new text rests on the auditor's independent agreement; the unit's `comparison.md` says so.

## Optional style notes (no repair made)

- Several Codex solutions cite standard results (Liouville, strong forms of Taylor's theorem, continuity of power series) without proof, which is acceptable at this level.
- `IB/2014/P1/q13B` `comparison.md` mentions "supplied examiner diagrams", but the question has no figure. The record was left as written, since evidence records are not rewritten.
- `IB/2022/P2/q12A` uses R for the semicircle radius, which clashes with R = P/Q in the question.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
