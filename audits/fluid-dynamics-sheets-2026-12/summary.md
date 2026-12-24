# 20% audit: IB Fluid Dynamics example sheets 1 to 3

- **Auditors:** fresh Claude Opus 5.6 subagents, at most two units each, in new contexts (6 batches).
- **Date:** 2026-12-24. **Seed:** `20261224`. **Sample:** 11 of the 51 sheet units (21.6%). The Tripos units of this course were audited separately in `private/audits/fluid-dynamics-course-2026-11`.
- **The draw:** the seed was first run on 2026-12-24 when only 48 units were solved. That draw of 10 was deleted before any auditor had seen it, and the sample was drawn again with the same seed from all 51 units.
- **Who wrote the solutions:** Claude Opus 5.6 wrote all 51. **This is a same-model audit, not a cross-model one:** solver, blind solver, comparator and auditor were separate contexts of one model.
- **Interruption:** batches 3 to 5 were stopped by a usage limit after their check scripts and before their reworks were written. The same agents were resumed and finished their reworks before opening a unit folder.
- **Blindness:** every auditor saved its reworks before opening a unit folder. One small exposure: for `sheet-3/qx15` the automatic git log showed a commit title saying that the solution states what the river's width need not satisfy; it contained no result.

## Results

| Measure | n = 11 |
|---|---:|
| Substantive errors | **0 / 11** |
| Transcription errors | **0 / 11** |
| Minor issues | 0 / 11 |
| Agree | 11 / 11 |

All 11 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered. An observed rate of 0/11 does not mean the sheets have no errors, and a same-model audit can miss mistakes that solver and auditor share.

## Optional wording remarks (not errors; not applied)

- `sheet-1/qx08`: one clause could say that the pressure is uniform across the thin sheet, so that the speed is U throughout it.
- `sheet-2/qx05`: the paragraph with Abel's test is more analysis than a supervisor would expect.
- `sheet-3/qx12`: the closing sentence on the dry disc for faster rotation is stated without its radius, b² = a² − (2/Ω)√(gV/π). The question does not ask for it.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
