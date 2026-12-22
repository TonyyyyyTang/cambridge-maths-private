# Whole-course 20% audit: IB Geometry

- **Auditors:** fresh Claude Opus 5.6 subagents, at most two units each, in new contexts (13 batches).
- **Date:** 2026-12-22. **Seed:** `20261222`. **Sample:** 25 of 122 `ai-draft` units (20.5%), all Tripos questions. No example-sheet unit lists Geometry. Two unsolved units of other courses that also list Geometry (`IB/2002/P3/q14E`, `IB/2002/P3/q4E`) are outside the population.
- **Who wrote the sampled solutions:** Claude Opus 5.5 wrote 19 and Claude Opus 5.6 wrote 6, according to the header of each `independent-solution.md`. No Codex unit is in this course, so **this is not a cross-model audit** in the sense of `CLAUDE.md`: auditor and solver are the same model or neighbouring versions of it.
- **Blindness:** each auditor read only its packet and the rendered source page before writing its reworks. There are three small exceptions, all recorded in the verdict files:
  - `IB/2025/P1/q2F` and `IB/2025/P3/q2E`: the session's automatic git log showed a commit title saying that the first and blind solvers agreed. It gave no mathematics.
  - `IB/2023/P3/q12E` and `IB/2024/P4/q11G`: the reworks were composed first, but were saved in the same step as the first reads of the unit folders, so there was no separate freeze.

## Results

| Measure | All (n = 25) | Opus 5.5 solutions (n = 19) | Opus 5.6 solutions (n = 6) |
|---|---:|---:|---:|
| Substantive errors | **0 / 25** | 0 / 19 | 0 / 6 |
| Transcription errors | **0 / 25** | 0 / 19 | 0 / 6 |
| Minor issues | 0 / 25 | 0 / 19 | 0 / 6 |
| Agree | 25 / 25 | 19 / 19 | 6 / 6 |

All 25 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered.

An observed rate of 0/25 does not mean the course has no errors, and a same-family audit can miss mistakes that solver and auditor share. A cross-model sample is therefore queued for Antigravity: `private/audits/geometry-claude-xmodel-2026-12` (seed `20261223`, 25 of 122).

## Defect in a printed question, confirmed blind

`IB/2025/P2/q11F` (b) asks for a local isometry from the whole punctured plane to the cone. The auditor proved independently that none exists. The stored solution already says so, proves it, and records it as an open issue.

## Optional wording remarks (not errors; not applied)

- `IB/2007/P3/q2A`: "double-angle formulae" should read "angle-difference formulae".
- `IB/2006/P1/q2H`: "up to a set of measure zero" is unnecessary, and "Equivalently, by Gauss-Bonnet." is a fragment.
- `IB/2016/P1/q3F`: the letter rho is used both for the distance and for the given radius.
- `IB/2007/P1/q2A`: say that the triangle's sides are shorter than pi and that the whole flat triangle projects; use new letters after triangulating.
- `IB/2004/P1/q3G`: Tonelli's theorem is outside the schedule; the limit of 1 - 1/Y would do.
- `IB/2015/P3/q14F` (ii), `IB/2017/P3/q5G`, `IB/2023/P3/q2E`, `IB/2025/P1/q2F`: one clause each would make a routine step explicit.
- `IB/2025/P2/q11F`: the non-existence proof uses covering-space language and could be set apart as a remark.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
