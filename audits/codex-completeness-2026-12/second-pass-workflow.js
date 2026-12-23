export const meta = {
  name: 'rescreen-pure-courses',
  description: 'Stricter itemised second screening of Analysis II and Linear Algebra answers, with hidden control cases',
  phases: [
    { title: 'Screen', detail: 'itemise every request per question, about 10 answers per agent' },
    { title: 'Confirm', detail: 'fresh agent confirms each flag and writes the fix' },
  ],
}
const { root, scratch, out, batches, controls } = args
const SCREEN = { type: 'object', properties: { questions: { type: 'array', items: { type: 'object', properties: {
  id: { type: 'string' },
  requests: { type: 'array', items: { type: 'object', properties: {
    asked: { type: 'string', description: 'the request in at most 12 words' },
    done: { type: 'string', enum: ['yes', 'partly', 'no'] },
    evidence: { type: 'string', description: 'if yes: the first words of the passage that does it; otherwise what is missing, quoting the solution' },
  }, required: ['asked', 'done', 'evidence'] } },
  suspected_error: { type: 'string', description: 'a wrong result or invalid proof step you checked yourself, else empty' },
}, required: ['id', 'requests', 'suspected_error'] } } }, required: ['questions'] }
const CONF = { type: 'object', properties: { units: { type: 'array', items: { type: 'object', properties: {
  id: { type: 'string' }, verdict: { type: 'string', enum: ['confirmed', 'rejected'] },
  kind: { type: 'string', enum: ['requested_step_missing', 'substantive_error', 'justification_gap', 'none'] }, summary: { type: 'string' },
}, required: ['id', 'verdict', 'kind', 'summary'] } } }, required: ['units'] }

const STANDARD = `Standard: mark as a strict Cambridge Tripos examiner who gives marks only for what is written.
- "Define X" / "What does it mean": there must be a sentence that says what X is. A construction, or first using the word later, is not a definition.
- "State the theorem": hypotheses AND conclusion must both be written as a statement, not left to be gathered from the proof.
- "State and prove": both a statement and a proof.
- "Prove", "show", "deduce", "verify", "is it true? justify": the decisive steps must be on the page: each direction of an "if and only if", the estimate that finishes an epsilon argument, the substitution or expansion that gives the result, why a named theorem's hypotheses hold when that is the point of the question. "By the axioms", "one checks", "substitution gives the result", "similarly" for something not similar, or a sentence that only restates the claim does not count.
- "Find", "calculate", "give an example": the answer AND enough working or verification.
Terse is fine when the decisive line is there. Notation, spelling, labels, style and length never matter. Standard results the question does not ask to be proved may be quoted.`

const screen = b => `Read all of "${scratch}/screen2/${b}.md": about ten Tripos or example-sheet questions, each with a stored solution. Check completeness, slowly, one question at a time. An earlier quick reading of answers like these missed real gaps, so do not assume an answer is complete because its mathematics is right.

${STANDARD}

For EVERY question: split it into its separate requests (each definition, statement, proof, direction, part, example, sketch, "justify"), and for each find the exact passage that carries it out. Answer yes, partly or no with the evidence. Use "partly" when an examiner would take off a mark. Also read the argument for correctness and report a suspected_error only after checking it yourself. Do not edit any file and do not look anything up in the repository. Return all the questions in the file.`

const confirm = fl => `You check flags raised by a strict reader against stored Cambridge Tripos answers. Repository root: "${root}". The reader may be too strict: judge each flag yourself.

${STANDARD}

Flags:
${JSON.stringify(fl)}

The unit folder of a Tripos question ID like IB/2010/P1/q4D is tripos/IB/2010/P1/q4D; of a sheet question like IB/linear-algebra/sheet-2/q03 it is courses/IB/linear-algebra/sheets/sheet-2/q03. For each flag read question.tex and solution.tex there (and any figure the solution uses), nothing else in the folder. Then:
- rejected: an examiner would not take off a mark, or the flag is mistaken.
- confirmed: a real gap or error. Confirm substantive_error only if your own derivation shows that a result or proof step is wrong or a part is unanswered.
For each CONFIRMED unit write ${out}/findings/<ID with / replaced by _>.yaml with the keys: id, kind, request (quoted from the question), problem (quote the exact step from solution.tex and say what is missing or wrong), suggested_fix (a complete corrected passage in the restricted LaTeX of AGENTS.md that replaces the quoted passage), check_note (how you verified the fix). Use YAML block scalars (|) for multi-line text. Confirm that the file loads with yaml.safe_load and that the fix passes: cd "${root}/scripts" && python3 -c "from tex_subset import render; import yaml; render(yaml.safe_load(open('../${out}/findings/<file>'))['suggested_fix'])".
Keep every correct result, use course methods, British spelling, and be as concise as a good exam answer. Do not edit the unit folders and never commit; other agents are working in this repository. Report one entry per flag.`

const results = await pipeline(batches,
  async b => {
    const s = await agent(screen(b), { label: `screen:${b}`, phase: 'Screen', schema: SCREEN, effort: 'high' })
    if (!s) throw new Error('screen failed ' + b)
    return s
  },
  async (s, b) => {
    const fl = s.questions.map(q => ({ id: q.id, gaps: q.requests.filter(r => r.done !== 'yes'), suspected_error: q.suspected_error })).filter(q => q.gaps.length || q.suspected_error.trim().length > 12)
    const live = fl.filter(f => !controls.includes(f.id)), parts = []
    for (let i = 0; i < live.length; i += 5) parts.push(live.slice(i, i + 5))
    const c = await parallel(parts.map((p, i) => () => agent(confirm(p), { label: `confirm:${b}:${i + 1}`, phase: 'Confirm', schema: CONF, effort: 'high' })))
    return { b, read: s.questions.length, controlsHit: fl.filter(f => controls.includes(f.id)), flagged: live.map(f => f.id), units: c.filter(Boolean).flatMap(x => x.units), lost: parts.filter((p, i) => !c[i]).flat().map(f => f.id) }
  })
const ok = results.filter(Boolean), all = ok.flatMap(r => r.units)
return { failed: batches.filter((b, i) => !results[i]), lost: ok.flatMap(r => r.lost), read: ok.map(r => `${r.b}:${r.read}/${r.flagged.length}`).join(' '), controlsHit: ok.flatMap(r => r.controlsHit), confirmed: all.filter(u => u.verdict === 'confirmed'), rejected: all.filter(u => u.verdict === 'rejected').map(u => u.id) }