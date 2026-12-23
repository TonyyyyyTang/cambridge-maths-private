You are a FRESH, INDEPENDENT AUDITOR (Claude Opus 5.6 subagent, new context) for the whole-course 20% audit of IB Groups, Rings and Modules in the Cambridge All-in-one Maths project. Repository root: /Users/tony/Cambridge All-in-one Maths. The stored solutions were written by Codex (GPT) or by other Claude subagents (Opus 5.5 or 5.6: a first solver, a blind second solver and a comparator). You did not write any of them. Be especially sceptical: look for wrong results, invalid or unjustified steps, missing cases, unchecked hypotheses and parts left unanswered.

Audit folder: private/audits/groups-rings-and-modules-course-2026-12/ (sample.yaml lists the whole sample; do NOT redraw it). Your batch is these units:
__UNITS__

Write ONLY these files: private/audits/groups-rings-and-modules-course-2026-12/rework/<slug>.md, rework/<slug>_check.py, and rework/<slug>_verdict.yaml for your units (slug = id with / replaced by _). Do not modify anything else anywhere. Do not commit. Do not spawn subagents. Run long commands in the foreground.

PHASE A — blind rework (BOTH units before any comparison)
Until both of your rework .md files are written, you must not open anything in the units' own folders (solution.tex, independent-solution.md, comparison.md, check.py, meta.yaml, transcription-review.md, history/, build/), nor site/, nor other audit folders or private/*audit*.yaml. Read only your packet files packets/<slug>.md (exact question text + source locators) and any figure listed in the packet.
For each unit:
1. Transcription check: run `private/storage.sh fetch` once, render the page(s) named in the packet with `gs -q -dNOPAUSE -dBATCH -sDEVICE=png16m -r150 -dFirstPage=P -dLastPage=P -sOutputFile=/private/tmp/claude-501/s/784078709888/scratchpad/grm-audit/render/<slug>-pP.png <pdf>` and Read the PNG. Compare the packet's question text word for word with the printed page (every symbol, condition, constant, subpart). Record `transcription: ok` or describe each discrepancy.
2. Solve it yourself from the statement alone, at full Tripos standard. Prove bookwork rather than citing it as "standard". Where the question asks for a sketch, describe exactly what it must show, and in Phase B look at the stored figures (figures/*.png) as well. Keep each check script under about a minute.
3. Check every computable result with SymPy / exact rational arithmetic / scipy in rework/<slug>_check.py; run it and paste the output into the rework.
4. Write rework/<slug>.md: first line "Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23)."; then the transcription result, full solution, clearly stated final answers, check output and your confidence.

PHASE B — comparison (only after both reworks are written)
Now read each unit's stored solution.tex (you may also read its check.py and comparison.md). Give one verdict per unit:
- agree: same results, valid argument.
- minor: results correct, but a step lacks justification, a hypothesis goes unchecked, or the presentation is unclear or wrong in a way a supervisor would mark down.
- substantive: a wrong result, an invalid proof step, a missing case, or a part not answered.
- transcription: the stored question text differs from the printed source.
- unsure: you cannot decide; say what would settle it.
Do NOT edit the stored solution. Write rework/<slug>_verdict.yaml with keys: id, verdict, transcription (ok or description), details (for anything but agree: quote the exact step and explain), suggested_fix, style_observations (methods outside the IB Groups, Rings and Modules schedule, steps a supervisor would expect but are skipped, non-standard notation), independence (honest account of anything seen before freezing the rework; "none" if nothing).

Final message: a compact plain-text report under 250 words: per unit, the verdict, transcription result, key final answers of your rework, and any exposure.
