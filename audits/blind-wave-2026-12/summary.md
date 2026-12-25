# Blind audit of 350 further IB answers, 2026-12-25

- Scope: all remaining hard answers, every answer with a recorded reservation that had no blind audit, and 52 medium ones. Codex (GPT) for 292, Claude for 58 (same-model audit for those).
- Method: each question solved again from the question alone (rework/), then compared by a different agent (verdicts/).
- Result: 1 substantive error, 29 minor findings, 320 in agreement. The main agent checked every finding and repaired all 30 answers.
- The substantive error: IB/2019/P3/q20H (d). The second sample has size n-tilde in the paper but was transcribed with n, so the stored F test covered only equal sizes. Question, answer and check are corrected.
- This triggers a review of Statistics: every question not yet compared with an image of its page was then compared, formulas included: 187 questions, 0 errors, 8 of 8 planted errors found (../statistics-transcription-2026-12).
- The minor findings are thin or missing steps, two figures, one rounded digit and the convention for the stability domain (IB/2015/P2/q19D and IB/2026/P1/q5C now use y_n -> 0 like the other answers; to be confirmed against the lecture notes).
- Limits: the auditor is one model, the same as the solver for the Claude-written answers; no official answers were available.
- Misprints and unstated assumptions in the questions are listed in report.yaml under statement_problems.
