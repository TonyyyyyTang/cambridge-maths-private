# Whole-course 20% audit: IB Metric and Topological Spaces

- **Auditors:** fresh Claude Opus 5.5 subagents, two units each, in new contexts (11 batches). Batches 01–08 ran on 2026-12-16; the session was then paused at the user's request with no batch in flight, and batches 09–11 ran on 2026-12-17.
- **Seed:** `20261216`. **Sample:** 21 of 99 `ai-draft` units (21.2%): 19 of the 93 Tripos units and 2 of the 6 example-sheet units that list the course (one Analysis II sheet question with Topology in `also_courses`), each stratum rounded up.
- **Who wrote the sampled solutions** (from the commit that first recorded each unit `ai-draft`): Claude Opus 5.5 wrote 17 (2026-12-11 to 2026-12-16) and Codex (GPT) wrote 4. The audit is same-model for the first group and cross-model for the second. A cross-model audit of the Claude-written units is queued for Antigravity (`QUEUE.md` item 12, `topology-claude-xmodel-2026-12/`, seed 20261217, 17 of 82).
- **Blindness:** each auditor read only its packet and the rendered source page, and froze its reworks before opening the stored `solution.tex`, `check.py` or `comparison.md`. All auditors reported no exposure beyond file names in a directory listing. One auditor (batch 04, `IB/2026/P4/q11F`) appended a clearly labelled erratum to its own rework after phase B: its justification in (v) misdescribed how two copies of a triangle meet; its conclusion was unchanged and matched the stored solution.

## Results

| Measure | All (n = 21) | Codex solutions (n = 4) | Claude solutions (n = 17) |
|---|---:|---:|---:|
| Substantive errors | **0 / 21** | 0 / 4 | 0 / 17 |
| Transcription errors | **0 / 21** | 0 / 4 | 0 / 17 |
| Minor issues | 1 / 21 | 1 / 4 | 0 / 17 |
| Agree | 20 / 21 | 3 / 4 | 17 / 17 |

All 21 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered. As in the Optimisation, Complex Analysis and Variational Principles audits, the same-model 0/17 for Claude-written solutions is weak evidence about presentation; the cross-model audit is the stronger test.

## Minor finding and follow-ups (all done 2026-12-17 by the main agent, Claude Opus 5.5)

1. `IB/2004/P2/q15E` (Codex; verdict `minor`): a two-paragraph sketch of a 20-mark "prove" question. Expanded to a full write-up: explicit cylinders and their nesting, all topology and metric axioms, the two-sided ball/cylinder lemma (with d ≤ 2^{-n} possibly an equality, so 2^{-m} < r strictly), and both inclusions between the topologies. No result changed. Prior text in `history/2026-12-17-before-course-audit-repair.tex`; records in `audit.md` and `comparison.md`; independent hash updated; check re-run; paper rebuilt.
2. `IB/analysis-ii/sheet-2/qx19` and `IB/topology/sheet-2/qx01` (Codex; verdict `agree`): the auditor noted that their `check.py` tested nothing meaningful (one asserted `int(7!=7)==0`). Both questions are pure proofs, so the scripts were archived to `history/2026-12-17-check-before-course-audit-repair.py` and the computer check is recorded as not applicable with a reason.

Style points that were noted but not counted: several solutions state "open balls are open" or "sequentially closed implies closed" without the one-line proof; acceptable at IB level.
