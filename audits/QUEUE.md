# Antigravity audit queue

Whole-course cross-model audits of the IB courses the user has taken, then (items 10 onwards) of untaken courses whose solutions Claude wrote. Each folder below holds a prepared blind sample, packets and a `TASK.md`. Markov Chains is already done (`markov-course-2026-11`).

**Instruction for Antigravity:** take the first course in the "For Antigravity" list whose folder has no `report.yaml`, and carry out its `TASK.md` exactly. If that folder already has some `rework/*.md` files, continue it (skip finished reworks). Do one course per request unless told otherwise.

## For Antigravity (solutions written by Claude, so Gemini is the cross-model auditor)

2. `private/audits/complex-analysis-claude-xmodel-2026-12/TASK.md`: Complex Analysis, Claude-written units only, 12 questions
3. `private/audits/topology-claude-xmodel-2026-12/TASK.md`: Metric and Topological Spaces, Claude-written units only, 17 questions

## Reports finished

- `private/audits/optimisation-xmodel-2026-12/TASK.md`: Optimisation (solutions by Claude Opus 5.5), 21 questions (2026-12-25, checked by the main agent)
- `private/audits/groups-rings-and-modules-claude-xmodel-2026-12/TASK.md`: Groups, Rings and Modules (all solutions by Claude Opus 5.6), 31 questions (2026-12-25, checked by the main agent)
- `private/audits/geometry-claude-xmodel-2026-12/TASK.md`: Geometry (all solutions by Claude Opus 5.5 and 5.6), 25 questions (2026-12-25, checked by the main agent)
- `private/audits/methods-course-2026-11/TASK.md`: Methods, 68 questions
- `private/audits/complex-methods-course-2026-11/TASK.md`: Complex Methods, 29 questions
- `private/audits/fluid-dynamics-course-2026-11/TASK.md`: Fluid Dynamics, 27 questions
- `private/audits/quantum-mechanics-course-2026-11/TASK.md`: Quantum Mechanics, 37 questions
- `private/audits/electromagnetism-course-2026-11/TASK.md`: Electromagnetism, 24 questions
- `private/audits/numerical-analysis-course-2026-11/TASK.md`: Numerical Analysis, 24 questions
- `private/audits/statistics-course-2026-11/TASK.md`: Statistics, 27 questions
- `private/audits/analysis-ii-course-2026-11/TASK.md`: Analysis II, 59 questions
- `private/audits/linear-algebra-course-2026-11/TASK.md`: Linear Algebra, 49 questions

Open repairs from these reports are listed in `REPAIRS-2026-12-22.md`.
