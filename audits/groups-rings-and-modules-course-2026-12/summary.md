# Whole-course 20% audit: IB Groups, Rings and Modules

- **Auditors:** fresh Claude Opus 5.6 subagents, at most two units each, in new contexts (16 batches).
- **Date:** 2026-12-23. **Seed:** `20261223`. **Sample:** 31 of 152 `ai-draft` units (20.4%), all Tripos questions. No example-sheet unit lists this course.
- **Who wrote the solutions:** Claude Opus 5.6 wrote all 152, including the whole sample. **This is a same-model audit, not a cross-model one:** solver, blind solver, comparator and auditor were separate contexts of one model.
- **Blindness:** every auditor saved its reworks before opening a unit folder. One small exception is recorded in its verdict file: for `IB/2025/P2/q9E` the session's automatic git log showed the unit's commit title, which says that the two solvers agreed. It gave no mathematics. Some auditors opened another unit's verdict file after their freeze, for its format only.

## Results

| Measure | n = 31 |
|---|---:|
| Substantive errors | **0 / 31** |
| Transcription errors | **0 / 31** |
| Minor issues | 0 / 31 |
| Agree | 31 / 31 |

All 31 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered.

An observed rate of 0/31 does not mean the course has no errors, and a same-model audit can miss mistakes that solver and auditor share. A cross-model sample is therefore queued for Antigravity: `private/audits/groups-rings-and-modules-claude-xmodel-2026-12` (seed `20261224`, 31 of 152).

## Optional wording remarks (not errors; not applied)

- `IB/2004/P4/q2F`: in the statement of Gauss's lemma, put the condition deg f >= 1 with the hypothesis; mention that p = 2 is covered.
- `IB/2025/P2/q9E` (c): say that the intersection of the ideals (p_i^{e_i}) is I where the Chinese Remainder Theorem is quoted.
- `IB/2025/P3/q10E`: state c(0) = 0 in the definition of content.
- `IB/2022/P3/q10E`: the Smith forms diag(1,1,8) and diag(1,2,4) could be displayed.
- `IB/2016/P4/q2E`: a short proof of Gauss's lemma over Z would make the answer self-contained.
- `IB/2006/P3/q1E`: name Euclid's lemma where it is used.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
