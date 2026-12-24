# 20% audit: IB Complex Methods example sheets 1 to 3

- **Auditors:** fresh Claude Opus 5.6 subagents, at most two units each, in new contexts (8 batches).
- **Date:** 2026-12-23. **Seed:** `20261223`. **Sample:** 15 of the 73 sheet units (20.5%). The Tripos units of this course were audited separately in `private/audits/complex-methods-course-2026-11`.
- **Who wrote the solutions:** Claude Opus 5.6 wrote all 73. **This is a same-model audit, not a cross-model one:** solver, blind solver, comparator and auditor were separate contexts of one model.
- **Blindness:** every auditor saved its reworks before opening a unit folder. Two small exposures: for `sheet-3/qx27` the session's automatic git log showed the commit title, which names the misprint n for N; for `sheet-3/qx21` a neighbouring printed question names the Bromwich keyhole contour. Some auditors opened another unit's verdict file after their freeze, for its format only.

## Results

| Measure | n = 15 |
|---|---:|
| Substantive errors | **0 / 15** |
| Transcription errors | **0 / 15** |
| Minor issues | 0 / 15 |
| Agree | 15 / 15 |

All 15 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered. An observed rate of 0/15 does not mean the sheets have no errors, and a same-model audit can miss mistakes that solver and auditor share.

## Optional wording remarks (not errors; not applied)

- `sheet-3/qx21`: say that the transforms are analytic in Re s > 0 because the integrals converge absolutely there.
- `sheet-2/qx25`: say why the unfactorised logarithm cannot be used directly (branch points inside the circle).
- `sheet-3/qx19`: mention an example showing that a hypothesis is needed, such as f = sin(1/t).
- `sheet-1/qx14`: the proof of the exterior bijection is longer than the discussion needs.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
