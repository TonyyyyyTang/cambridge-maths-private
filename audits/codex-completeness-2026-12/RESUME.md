# Second screening pass: where to resume (2026-12-23)

The first pass was too lenient on Analysis II and Linear Algebra. The second pass uses about ten answers per agent, a strict examiner standard and an itemised list of requests. On seven hidden known gaps it found all seven. It is paused at the user's request.

- Done: 13 of 43 batches (123 answers), 22 further gaps confirmed, no wrong result.
- Left: 30 batches (290 answers), listed by batch in `second-pass-remaining.json`.
- To continue: for each batch write `SCRATCH/screen2/<batch>.md` with each unit's ID, `question.tex` and `solution.tex`, then run the Workflow `second-pass-workflow.js` with args `{root, scratch, out: "private/audits/codex-completeness-2026-12", controls: [], batches: [...]}`. Six or seven batches use about a tenth of a five-hour window on the Pro plan. Skip units already in `findings/`.
- Then add the new findings to `../REPAIRS-2026-12-23.md`.
- The other Codex-written courses had only the lenient first pass, so they probably hold more small gaps. The user has not yet decided whether to run them through the second pass.
