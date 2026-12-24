# 20% audit: IB Electromagnetism example sheets 1 to 3

- **Auditors:** fresh Claude Opus 5.6 subagents, at most two units each, in new contexts (6 batches).
- **Date:** 2026-12-23. **Seed:** `20261223`. **Sample:** 11 of the 51 sheet units (21.6%). The Tripos units of this course were audited separately in `private/audits/electromagnetism-course-2026-11`.
- **Who wrote the solutions:** Claude Opus 5.6 wrote all 51. **This is a same-model audit, not a cross-model one:** solver, blind solver, comparator and auditor were separate contexts of one model.
- **Blindness:** every auditor saved its reworks before opening a unit folder. One small exposure: for `sheet-3/qx14` the session's automatic git status showed a commit title saying that the first and blind solutions agreed; it contained no mathematics. One auditor opened another unit's verdict file after its freeze, for its format only.

## Results

| Measure | n = 11 |
|---|---:|
| Substantive errors | **0 / 11** |
| Transcription errors | **0 / 11** |
| Minor issues | 0 / 11 |
| Agree | 11 / 11 |

All 11 audit check scripts exit 0 when re-run by the main agent. No full-course review was triggered. An observed rate of 0/11 does not mean the sheets have no errors, and a same-model audit can miss mistakes that solver and auditor share.

## Optional wording remarks (not errors; not applied)

- `sheet-1/qx07`: ρ is used for the plane polar radius, which is also the usual symbol for charge density.
- `sheet-1/qx08`: φ is written where the sheet prints Φ.
- `sheet-1/qx11`: c is used both for the shift of origin and as a corner index.
- `sheet-3/qx07`: F_{μν}F^{μν} = 2(B² − E²/c²) is quoted without its one-line computation.
- `sheet-3/qx07` and `sheet-3/qx09` use opposite metric signatures; each states its own.

Per-unit evidence: `report.yaml`, `rework/<slug>.md`, `rework/<slug>_check.py`, `rework/<slug>_verdict.yaml`.
