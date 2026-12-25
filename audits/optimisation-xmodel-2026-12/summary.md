# Cross-Model Audit Summary: IB Optimisation (`optimisation-xmodel-2026-12`)

**Scope:** 21 / 102 `ai-draft` Tripos units (`20.59%`, seed `20261214`, 0 example-sheet units).
**Auditor:** Gemini via Antigravity (extra-high reasoning effort), cross-model to the Claude Opus 5.5 solver.
**Date:** 2026-12-25.
**Independence:** Strictly blind Phase A across all 21 units (21 rework files + 17 exact-arithmetic/numerical check scripts frozen before opening any stored `solution.tex`, `STYLE.md`, schedule, or schema reference; no other audit folder or unit evidence files opened at any point).

---

## Error Rates

| Metric | Observed Rate | Count |
|---|---|---:|
| **Substantive error rate** | **0.0%** | **0 / 21** |
| **Minor error rate** | **4.8%** | **1 / 21** |
| **Transcription error rate** | **0.0%** | **0 / 21** |
| **Unsure rate** | **0.0%** | **0 / 21** |
| **Agree** | **95.2%** | **20 / 21** |

- **Full-course review triggered (AGENTS.md):** **No** (`0` substantive errors, `0` transcription errors).
- **Transcription verification:** Every question statement and all 4 question figures (`sugar-production.png`, `transport-costs.png`, `game-payoffs.png`, `capacity-network.png`) were checked symbol-by-symbol against zoomed 250 DPI crops of the archived Tripos PDFs; all 21/21 are `transcription: ok`.
- **Computational verification:** All 17 computable problems passed independent exact-rational or high-precision checks, and every individual pivot tableau in the 4 stored simplex solutions plus the parametric flow in `IB/2024/P3/q19H` was programmatically verified entry-by-entry.

---

## Questions Needing Attention (by Severity)

### Substantive Errors (0)
None.

### Transcription Errors (0)
None.

### Minor Errors (1)

1. **`IB/2024/P3/q19H`** (`tripos/IB/2024/P3/q19H/solution.tex`) — *Results and main proof correct; factual slip in cut-edge parenthetical and minor augmentation precision gaps.*
   - **Problem 1 (Part (b), line 46):** Quotes: `"$S_2=\{s,r,a,b,c,e,f\}$. The edges leaving $S_2$ are $ct$, $bd$ and $eg$ (the edge $de$ enters $S_2$), so $C(S_2)=6+3+2=11$."` Two edges enter $S_2$ from $\bar{S}_2 = \{d,g,t\}$: both $de$ (capacity $3$) and $dc$ (capacity $5$). Saying `"(the edge $de$ enters $S_2$)"` omits $dc$ (contrast $S_1$ on line 45, which lists both entering edges $af$ and $de$). Entering edges do not affect $C(S_2)=11$, so the capacity is unaffected.
   - **Problem 2 (Part (a), lines 25–27):** When defining augmenting paths on a general directed graph $G=(V,E)$ that may contain anti-parallel edges, the proof does not state that each step is treated as a single type (e.g. forward if both forward and backward conditions hold), and checks flow conservation at source $1$ and intermediate vertices without explicitly noting that net outflow at sink $n$ updates from $-\delta$ to $-(\delta+\varepsilon)$.
   - **Suggested fix:** Change `(the edge $de$ enters $S_2$)` to `(the edges $dc$ and $de$ enter $S_2$)`, add `; if both hold, we treat the step as forward` to the augmenting-path definition in (a), and add one clause noting the sink outflow updates to $-(\delta+\varepsilon)$.

---

## Style & Schedule Observations (Across All 21 Units)

- **Overall quality:** Very high alignment with both the IB Optimisation schedule (`private/raw/schedules/schedules-2025-26.pdf`) and `templates/STYLE.md`. Zero American spellings across all 21 solutions, zero bold emphasis inside mathematics, exact matching of explicit part labels, and thorough handling of subtle edge cases (e.g., the non-unique optimal face in `IB/2010/P4/q20E`, boundary zeros/ties in `IB/2018/P3/q21H`, $n=1$ in `IB/2004/P4/q20G`, and basis-feasibility check before shadow pricing in `IB/2011/P4/q20H`).
- **Schedule note (`IB/2002/P4/q5H`, `IB/2004/P4/q10G`, `IB/2024/P3/q19H`):** All three prove max-flow min-cut for general real capacities via compactness in $\mathbb{R}^{|E|}$ rather than Ford–Fulkerson termination in the rational case. This is strictly stronger and stays within Part IA/IB Analysis; optionally adding one sentence linking to Ford–Fulkerson in the rational case would tie directly to the schedule wording.
- **Minor polish items:**
  - `IB/2023/P2/q7H`: drop the non-IB term "coercive" and include a one-line derivative check for strict convexity of $x^2, y^4, z^6$.
  - `IB/2002/P3/q15H`: qualify the general Phase One remark on line 16 ("provided the artificial variables have left the basis").
  - `IB/2010/P3/q21E`: replace `\R` with `\mathbb{R}` for consistency with the rest of the course.
  - Standardise italic vs upright lead-ins (`\emph{Theorem ...}`, `\emph{Proof.}` vs plain text) in a future style pass.
