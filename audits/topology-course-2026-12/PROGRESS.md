# Topology whole-course 20% audit: interim state (paused 2026-12-16 at the user's request)

Sample: sample.yaml (seed 20261216; 21 of 99 units; 19 of 93 Tripos, 2 of 6 sheet). Never redraw it.
Auditors: fresh Claude Opus 5.5 subagents, AUDITOR_PROMPT.md (placeholders __UNITS__, __RENDER_DIR__, __DATE__), two units per batch.

## Done (16 of 21): verdict files in rework/, all 16 audit check scripts re-run by the main agent and passing
- batch 01: IB/analysis-ii/sheet-2/qx19 agree; IB/topology/sheet-2/qx01 agree (both stored check.py near-vacuous: candidates for no_check_reason)
- batch 02: IB/2009/P2/q4F agree; IB/2020/P2/q2E agree
- batch 03: IB/2019/P3/q3G agree; IB/2023/P4/q2G agree
- batch 04: IB/2026/P4/q11F agree (auditor appended a labelled erratum to its own rework (v) justification after phase B; conclusion unchanged); IB/2018/P3/q3E agree
- batch 05: IB/2017/P4/q13E agree; IB/2007/P4/q14A agree
- batch 06: IB/2023/P2/q2G agree; IB/2010/P4/q13H agree
- batch 07: IB/2004/P2/q15E minor (terse sketch; results correct); IB/2022/P4/q2G agree
- batch 08: IB/2025/P2/q10G agree; IB/2003/P2/q4E agree
Interim: 0 substantive, 0 transcription, 1 minor of 16. Exposure: none reported.

## Still to do (5 of 21)
- batch 09: IB/2017/P3/q3E, IB/2018/P4/q13E
- batch 10: IB/2012/P3/q3F, IB/2021/P3/q11F
- batch 11: IB/2015/P4/q13E
Then: tools/assemble_course_audit.py -> report.yaml and summary.md (solver provenance from git), review, repair minor
findings (archive to history/ first), queue a cross-model Antigravity audit (QUEUE.md).
