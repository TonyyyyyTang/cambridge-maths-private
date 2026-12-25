# Cross-Model Audit Summary: IB Groups, Rings and Modules (Claude Opus 5.6 Units)

- **Date:** 2026-12-25
- **Auditor:** Gemini (extra-high reasoning) via Antigravity (cross-model to the Claude Opus 5.6 solver)
- **Scope & Sample:** 31 of 152 Claude Opus 5.6 `ai-draft` Tripos units (`20.39%`, `ceil(20%)`, seed `20261224`, 0 example-sheet units in population)
- **Independence:** Strictly blind Phase A across all 31 units (all 31 zoomed 300-DPI transcription checks, full independent Tripos proofs, and 31 pure-Python 3.13 verification scripts were frozen and verified passing before opening any stored `solution.tex`, `question.tex`, `STYLE.md`, schedule, or report template; `groups-rings-and-modules-course-2026-12` was never opened)
- **Full-course review triggered:** **No** (`full_course_review_triggered: false`)

## Error Rates

| Metric | Count | Rate |
|---|---:|---:|
| **Substantive errors** (`substantive`) | **0 / 31** | **0.0%** |
| **Minor errors** (`minor`) | **0 / 31** | **0.0%** |
| **Transcription errors** (`transcription`) | **0 / 31** | **0.0%** |
| **Unsure** (`unsure`) | **0 / 31** | **0.0%** |
| **Agree** (`agree`) | **31 / 31** | **100.0%** |

All 31 blind packets match their stored `question.tex` verbatim (0 diffs) and match the zoomed 300-DPI archived exam PDFs word for word and symbol by symbol (`transcription: ok`, 31/31; only harmless LaTeX typesetting equivalents such as `\le` vs slanted `\leqslant` or `\cdots` vs `\ldots` occurred). All 31 independent verification scripts in `rework/*_check.py` pass (`exit 0`).

## Questions Needing Attention (by Severity)

- **Substantive (0):** None.
- **Transcription (0):** None.
- **Minor (0):** None.
- **Unsure (0):** None.

Notably, the stored Claude Opus 5.6 solutions handled every classic mathematical trap in the sample cleanly:
- `IB/2019/P4/q11G(c)`: caught that the literal printed question over $GL_{10}(\mathbb{Q})$ has answer **$0$** (since $X^7 - 4X^3 = X^3(X^2-2)(X^2+2)$ has root $0$, forcing singular matrices) and also proved the intended count of **$5$** similarity classes in $M_{10}(\mathbb{Q})$.
- `IB/2008/P3/q11G`: ruled out *all* norms on $\mathbb{Z}[\sqrt{-7}]$ via non-PID ($I = (2, 1+\sqrt{-7})$) and used sequential rounding in $\mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$ to achieve the sharp Euclidean bound $11/16 < 1$ (avoiding the naive coordinatewise rounding trap at $(1/2, 1/2)$).
- `IB/2018/P2/q11G(b)(ii)`: explicitly handled the $f(0) = 0$ case via $2 \cdot \frac{1}{2}f(X)$ without dividing by $0$.
- `IB/2025/P1/q9E(b)`, `IB/2026/P2/q9E`, `IB/2008/P4/q11G`, `IB/2022/P3/q1E`, `IB/2006/P4/q2E`, `IB/2015/P1/q10F`: checked finiteness/cardinality hypotheses, arbitrary-rank bases, $(X-1)^2 = X^2+X+1$ in $\mathbb{F}_3[X]$, $s \in N_G(P) \implies s \in P$, and constructive realization of both $n_3 = 1$ and $n_3 = 7$ for order $2835$.

## Optional Style & Polish Observations (All `agree`)

No Part II methods were used anywhere, and British spelling (`factorisation`, `centre`, `stabiliser`, `centraliser`, `normaliser`) is consistent across all 31 solutions. A future style pass against `templates/STYLE.md` and `schedules-2025-26.pdf` could tidy:
1. **Brief clarifications a supervisor might note in margins:** `IB/2019/P4/q11G` (state the $k = 0$ fallback when $p \nmid d_i$ in (b), and add one line on $\dim_{\mathbb{Q}}(p^{k-1}V/p^kV) = (\deg p)\,n(p,k)$ and companion matrices in (c)); `IB/2025/P2/q9E` (note $\bigcap (p_i^{e_i}) = I$ in the bonus CRT remark of (c), which also uses ring-theoretic CRT beyond the explicit schedule wording after the direct proof); `IB/2008/P1/q10G` (recall order-$4$ abelianness from IA Groups); `IB/2006/P2/q2E` (1-line linear-independence check for $u, e_2, e_1$); `IB/2015/P3/q1F` & `IB/2023/P1/q9E` (note $k \ge 1$ so empty generating sets don't arise); `IB/2018/P2/q11G` (explicitly state $0 \in I_1 \subseteq I$).
2. **Minor notation/spelling consistency:** `nonzero` instead of `non-zero` in `IB/2008/P3/q11G` and `IB/2019/P4/q11G`; `\mathbb{Z}/7` and `\mathbb{Z}/2 \oplus \mathbb{Z}/12` vs `\mathbb{Z}/n\mathbb{Z}` in `IB/2015/P1/q10F` and `IB/2015/P2/q11F`; mixed `\ne`/`\neq` in four files (`IB/2004/P1/q13F`, `IB/2009/P3/q1F`, `IB/2025/P1/q9E`, `IB/2025/P2/q9E`); and italic `GL_n` (`IB/2019/P4/q11G`, `IB/2024/P3/q1E`) vs `\mathrm{GL}_2` (`IB/2023/P3/q1E`).
