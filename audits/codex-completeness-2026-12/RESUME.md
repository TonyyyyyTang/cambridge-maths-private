# Second screening pass: finished (2026-12-23)

The first pass was too lenient on Analysis II and Linear Algebra. The second pass used about ten answers per agent, a strict examiner standard and an itemised list of requests. On seven hidden known gaps it found all seven (tested in the first 13 batches; the last 30 had no control cases).

- Done: all 43 batches (413 answers), 82 further gaps confirmed, no wrong result. First 13 batches: 123 answers, 22 confirmed. Last 30 batches: 290 answers, 69 flagged, 60 confirmed, 9 rejected.
- Findings are in `findings/`, one file per unit, and are listed in `../REPAIRS-2026-12-23.md`. The repairs themselves have not been made.
- `second-pass-remaining.json` is kept as the record of which answers the last 30 batches read.
- The other Codex-written courses had only the lenient first pass, so they probably hold more small gaps. The user has not yet decided whether to run them through the second pass. To do so, write `SCRATCH/screen2/<batch>.md` with each unit's ID, `question.tex` and `solution.tex`, about ten units per batch, then run the Workflow `second-pass-workflow.js` with args `{root, scratch, out: "private/audits/codex-completeness-2026-12", controls: [], batches: [...]}`. Skip units already in `findings/`.
