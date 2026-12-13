# Whole-course 20% audit: IB Optimisation

- **Auditors:** fresh Claude Opus 5.5 subagents, two units each, in new contexts. The solvers, blind solvers and comparators were also Claude Opus 5.5, so this is a **same-model audit**.
- **Date:** 2026-12-13. **Seed:** `20261231`. **Sample:** 21 of 102 `ai-draft` Tripos units (20.6%). There are no Optimisation example-sheet units yet.
- **Blindness:** each auditor read only its packet (exact question text and source locators), the rendered source page and any figure listed in the packet. It wrote and froze both reworks before opening the stored `solution.tex`, `check.py` or `comparison.md`. Two auditors opened the question's own figure, which the packet allows. One interrupted auditor had left a partial check script for IB/2025/P4/q18H. The main agent moved it out of the audit folder unread, and a new auditor redid that unit from scratch.

## Results

| Measure | Result |
|---|---:|
| Substantive errors | **0 / 21** |
| Transcription errors | **0 / 21** |
| Minor issues | 0 / 21 |
| Unsure | 0 / 21 |
| Agree | 21 / 21 |
| Audit check scripts re-run by the main agent | 21 / 21 exit 0 |

No full-course review was triggered.

## How far to trust this

The cross-model audits by Gemini via Antigravity found minor issues in 14–31% of units (Markov Chains 4/29, Methods 21/68, Complex Methods 8/29). A same-model audit finding none suggests these auditors are more lenient towards the house style, or share its blind spots. Treat 0/21 as an upper-bound check on wrong results, not as evidence that the presentation is clean. A cross-model audit of Optimisation should be queued for Antigravity.

## Optional style notes (no repair needed)

The auditors recorded these in `style_observations`. None changes a result.

- `IB/2008/P4/q20H` (ii): optimality rests on the Lagrange multiplier theorem plus compactness. Applying the course's Lagrangian sufficiency theorem to log f would keep the answer inside the IB Optimisation course.
- `IB/2012/P3/q21H` (i): uses the equivalence of basic feasible solutions and extreme points without stating it, although the question asks for it.
- `IB/2017/P4/q20H` (b): does not give the one-line weak-duality reason why the algorithm can stop when t is not labelled.
- `IB/2005/P3/q20D` (c), `IB/2005/P1/q8D`, `IB/2025/P4/q18H` (a): strong duality is cited rather than proved, which is normal for these questions.
- `IB/2015/P2/q9H`: "x ± εd is in S for small ε" is asserted without saying why the inactive constraints stay satisfied.
- `IB/2026/P4/q18H` (iii): could add that A_i and −A_i are dependent columns, so at most one of u_i and v_i is positive.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
