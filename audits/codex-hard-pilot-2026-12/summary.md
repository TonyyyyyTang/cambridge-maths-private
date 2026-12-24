# Pilot blind audit of 40 hard Codex-written answers, 2026-12-24

- Sample: 40 of the 102 Codex-written Section II Tripos answers with difficulty at least 4 and no earlier Claude or Gemini blind audit. Seed 20261224, stratified by course (sample.yaml).
- Method: each question was solved again from the question alone (rework/), then a different agent compared the two answers (verdicts/).
- Result: 0 substantive errors, 4 minor findings, 36 in agreement. The main agent read the 4 findings, agreed with them and repaired the answers. With 0 errors in 40, an error rate of a few per cent in the other hard answers is not excluded.
- Convention to check against the course notes: IB/2024/P2/q17D now defines the linear stability domain by y_n -> 0 (open sets), as the other stored answers do. No lecture notes are archived.
- Transcription: one missing word (IB/2025/P2/q18H), restored. A word-level comparison of all 2002 Tripos questions with the PDF text found no other missing word; it does not read formulas and does not cover example sheets.
- Review of the 54 repairs of the same day (repair-review.yaml): 5 of 5 planted errors found, no mathematical error, 3 wording or notation slips, all repaired. The reviewers are the same model as the repairer.
- Question statements with a misprint or an unstated assumption are listed in report.yaml under statement_problems.
