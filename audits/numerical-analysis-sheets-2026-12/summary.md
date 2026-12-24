# 20% audit: IB Numerical Analysis example sheets 1 to 3

- **Auditors:** fresh Claude Opus 5.6 subagents, at most two units each, in new contexts (5 batches).
- **Date:** 2026-12-24. **Seed:** `20261224`. **Sample:** 9 of the 42 sheet units (21.4%), drawn once, after all 42 were solved. The Tripos units of this course were audited separately in `private/audits/numerical-analysis-course-2026-11`.
- **Who wrote the solutions:** Claude Opus 5.6 wrote all 42. **This is a same-model audit, not a cross-model one:** solver, blind solver, comparator and auditor were separate contexts of one model.
- **Blindness:** every auditor saved its reworks before opening the folder of a unit it was auditing. For `sheet-3/qx07` the auditor was allowed the statement of `sheet-3/qx06`, which the question refers to. One small exposure: for `sheet-3/qx08` the startup context showed that the unit was solved, that two solutions agreed and that it concerns Givens rotation counts, but no result beyond the question.

## Results

| Measure | n = 9 |
|---|---:|
| Substantive errors | **0 / 9** |
| Transcription errors | **0 / 9** |
| Minor issues | 0 / 9 |
| Agree | 9 / 9 |

All 9 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered. An observed rate of 0/9 does not mean the sheets have no errors, and a same-model audit can miss mistakes that solver and auditor share.

## Optional wording remarks (not errors; not applied)

- `sheet-2/qx06`: the last part could say that the method is still explicit. The sheet drops the word there, and the formula fails for backward Euler.
- `sheet-3/qx08`: the solution writes the rotation as Ω^{[p,q]}, while question 7 of the sheet writes Ω^{(p,q)}. It is defined before use.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
