export const meta = {
  name: 'blind-medium-1',
  description: 'Blind rework and comparison of stored answers without a blind audit, in risk order',
  phases: [
    { title: 'Blind rework', detail: '5 questions each, question text only' },
    { title: 'Compare', detail: 'a different fresh agent compares each batch with the stored answers' },
  ],
}
const root = '/Users/tony/Cambridge All-in-one Maths', scratch = '/private/tmp/claude-501/s/808217661037/scratchpad'
const blind = [["IB/2021/P2/q12B", "IB/2006/P4/q15D", "IB/2011/P2/q13A", "IB/2013/P1/q16D", "IB/2022/P1/q15D"], ["IB/2021/P1/q12G", "IB/2004/P1/q16A", "IB/2007/P4/q15F", "IB/2018/P2/q18C", "IB/2016/P2/q18D"], ["IB/2025/P4/q12A", "IB/2016/P4/q14A", "IB/2026/P4/q12C", "IB/2006/P2/q17G", "IB/2010/P2/q18C"], ["IB/2003/P1/q16B", "IB/2016/P1/q13A", "IB/2019/P1/q16A", "IB/2022/P3/q15D", "IB/2006/P3/q17G"], ["IB/2022/P4/q12A", "IB/2010/P2/q13A", "IB/2011/P1/q16D", "IB/2008/P3/q17B", "IB/2016/P1/q16D"], ["IB/2023/P3/q15D", "IB/2007/P1/q16E", "IB/2001/P1/q15G", "IB/2013/P3/q18A", "IB/2019/P3/q18C"], ["IB/2015/P1/q16A", "IB/2018/P3/q17C", "IB/2019/P1/q17C", "IB/2017/P4/q18D", "IB/2010/P4/q18B"], ["IB/2005/P1/q16H", "IB/2006/P4/q18A", "IB/2021/P3/q16A", "IB/2022/P4/q16C", "IB/2024/P1/q16D"], ["IB/2017/P2/q18C", "IB/2019/P4/q18C", "IB/2010/P1/q17B", "IB/2007/P1/q17D", "IB/2021/P1/q16A"], ["IB/2016/P3/q17D", "IB/2018/P1/q17D", "IB/2014/P3/q18B", "IB/2018/P4/q18D", "IB/2001/P4/q16G"], ["IB/2016/P1/q17C", "IB/2006/P3/q10H", "IB/2009/P4/q10G", "IB/2004/P2/q12E", "IB/2017/P2/q10F"], ["IB/2011/P1/q17B", "IB/2013/P3/q10E", "IB/2003/P3/q19G", "IB/2023/P1/q8F", "IB/2016/P1/q9F"], ["IB/2006/P1/q9H", "IB/2004/P4/q11E", "IB/2024/P1/q8G", "IB/2008/P1/q9E", "IB/2012/P3/q10F"], ["IB/2015/P2/q10E", "IB/2021/P4/q8E", "IB/2003/P2/q15E", "IB/2007/P1/q9G", "IB/2017/P4/q10F"], ["IB/2023/P3/q9F", "IB/2001/P4/q15C", "IB/2014/P4/q10G", "IB/2018/P2/q10E", "IB/2021/P2/q8E"], ["IB/2017/P3/q10F", "IB/2023/P1/q19H", "IB/2013/P3/q15C", "IB/2009/P1/q14B", "IB/2022/P4/q14B"], ["IB/2011/P4/q10G", "IB/2019/P2/q20H", "IB/2009/P2/q15B", "IB/2020/P1/q14B", "IB/2011/P4/q17A"], ["IB/2009/P1/q19H", "IB/2007/P1/q19C", "IB/2019/P4/q17B", "IB/2024/P4/q14B", "IB/2006/P3/q15G"], ["IB/2017/P2/q20H", "IB/2018/P1/q20H", "IB/2015/P2/q16C", "IB/2018/P3/q15A", "IB/2021/P4/q14C"], ["IB/2016/P2/q20H", "IB/2006/P2/q20C", "IB/2024/P1/q13B", "IB/2016/P1/q14A", "IB/2004/P1/q17B"], ["IB/2013/P1/q14B", "IB/2022/P3/q17C", "IB/2013/P2/q19C", "IB/2011/P1/q18B", "IB/2021/P3/q17B"], ["IB/2016/P2/q16A", "IB/2006/P3/q19D", "IB/2011/P2/q19B", "IB/2022/P1/q17C", "IB/2014/P2/q17A"], ["IB/2014/P3/q19C", "IB/2017/P1/q18C", "IB/2010/P3/q19C", "IB/2019/P3/q19C", "IB/2024/P2/q15A"], ["IB/2020/P2/q17C", "IB/2021/P2/q17B", "IB/2021/P1/q17B", "IB/2023/P3/q17B", "IB/2020/P1/q15A"], ["IB/2009/P3/q19C", "IB/2005/P3/q19F", "IB/2015/P3/q19D", "IB/2001/P3/q16E", "IB/2023/P2/q15D"], ["IB/2021/P4/q15C", "IB/2006/P2/q16B", "IB/2021/P2/q15C", "IB/2024/P4/q17H", "IB/2022/P1/q18H"], ["IB/2021/P1/q14C", "IB/2001/P2/q18F", "IB/2008/P1/q15A", "IB/2020/P2/q18H", "IB/2009/P1/q18H"], ["IB/2010/P1/q15D", "IB/2022/P1/q14B", "IB/2022/P4/q17H", "IB/2011/P3/q20H", "IB/2021/P3/q18H"], ["IB/2002/P1/q18D", "IB/2014/P1/q15A", "IB/2013/P3/q20H", "IB/2011/P4/q19H", "IB/2004/P2/q21H"], ["IB/2025/P4/q15C", "IB/2022/P4/q15B", "IB/2007/P2/q19C", "IB/2003/P4/q12H", "IB/2005/P4/q14A"]]
const AUD = `${root}/private/audits/blind-medium-2026-12`
const slug = id => id.replaceAll('/', '_')
const SOLVE = { type: 'object', properties: { questions: { type: 'array', items: { type: 'object', properties: {
  id: { type: 'string' }, file_written: { type: 'boolean' }, check_passed: { type: 'string', enum: ['yes', 'no', 'not applicable'] },
  confidence: { type: 'string', enum: ['high', 'medium', 'low'] },
  statement_problem: { type: 'string', description: 'a misprint, ambiguity or unstated assumption found in the question, else empty' },
  exposure: { type: 'string', description: 'anything about the stored answer seen by accident, else empty' },
}, required: ['id', 'file_written', 'check_passed', 'confidence', 'statement_problem', 'exposure'] } } }, required: ['questions'] }
const CMP = { type: 'object', properties: { questions: { type: 'array', items: { type: 'object', properties: {
  id: { type: 'string' }, verdict: { type: 'string', enum: ['agree', 'minor', 'substantive', 'unsure'] },
  rework_error: { type: 'string', description: 'an error in the blind rework, else empty' },
  transcription: { type: 'string', description: 'any difference between the packet and the original page, with both readings; else exactly: same' },
  details: { type: 'string', description: 'for agree: one sentence; otherwise the exact stored step quoted, what is wrong, and the correct version' },
}, required: ['id', 'verdict', 'rework_error', 'transcription', 'details'] } } }, required: ['questions'] }
const RULES = `Never edit anything outside the folder named for your output, never commit, and do not start other agents. The project instructions about reading handoff files, continuing unfinished work and committing do not concern you.`
const page = `gs -q -dNOPAUSE -dBATCH -sDEVICE=png16m -r130 -dFirstPage=P -dLastPage=P -sOutputFile=${scratch}/pages4/SLUG.png "${root}/<archive path from the packet>"`

const solve = b => `You are the blind solver in an audit of Cambridge Tripos answers. Another model wrote stored answers; your independent solutions will be compared with them, so your own correct reasoning is what matters.

Questions (one packet each):
${b.map(i => `- ${AUD}/packets/${slug(i)}.md`).join('\n')}

Blindness: read only these packets and any question figure they list. Do not open the unit folders under ${root}/tripos or ${root}/courses, any other file in ${root}/private/audits, the git history, STATUS.md or catalog files, any other file in ${scratch}, and do not search the repository or the web. If you see anything of a stored answer by accident, report it in "exposure".

For each question, taken on its own:
1. Solve every part completely from the statement, at the level of a full Tripos answer. Prove what the question asks to prove; check hypotheses, signs, constants, boundary and degenerate cases. State the final results clearly.
2. If the statement looks inconsistent or misprinted, open the original page: ${page}, and say what you find.
3. Where a result can be computed, write ${AUD}/rework/SLUG_check.py testing your results with SymPy or numerics (at most about 20 seconds) and run it. Test the claims themselves, not a restatement.
4. Write ${AUD}/rework/SLUG.md: the full solution, a "Final results" list, the check output and your confidence.
SLUG is the packet's file name without .md. Be concise in the write-up but omit no decisive step. ${RULES}`

const compare = (b, r) => `You compare stored Cambridge Tripos answers with an independent blind rework. Neither is assumed right, and some stored answers may contain errors.

For each question ID below read the packet ${AUD}/packets/SLUG.md, the rework ${AUD}/rework/SLUG.md (SLUG is the ID with / replaced by _), then the stored answer, a frozen copy at ${scratch}/stored4/SLUG.tex (look at a figure it uses if one matters). Work from these copies only: do not open the unit folders under ${root}/tripos, the git history, or other audit files.
IDs: ${b.join(', ')}
The solver's notes: ${JSON.stringify(r.questions)}

First compare the question in the packet with the original page, above all its formulas, conditions and signs: ${page}. Report any difference in "transcription".
Then compare every requested result, and read the stored argument line by line as a strict examiner: recompute each displayed formula, sign, factor and inequality, also where the final result agrees. Where the two differ, settle it by your own derivation or a computation, not by majority. Also check anything both could have got wrong in the same way: constants, signs, ranges, degenerate cases, a misreading of the question.
Verdicts for the stored answer: agree (right results, valid argument); minor (results right, but a step lacks justification, a hypothesis is unchecked, or a requested item is thin enough to lose a mark); substantive (a wrong result or a false statement in the argument, an invalid proof step, a missing case, or a part not answered; use it only when your own derivation shows it); unsure (say what would settle it). Style, spelling, terseness and choice of method are not findings. Report every finding of a question, not only the worst.
For each question write ${AUD}/verdicts/SLUG.yaml with the keys id, verdict, details, suggested_fix (corrected LaTeX passage, only if not agree), rework_error, transcription, how_checked. Use YAML block scalars (|) for multi-line text and confirm that it loads with yaml.safe_load. ${RULES}`

const out = await pipeline(blind,
  (b, _, i) => agent(solve(b), { label: `blind ${i + 1}`, phase: 'Blind rework', schema: SOLVE, effort: 'high' }),
  (r, b, i) => {
    if (!r) throw new Error('no rework ' + i)
    return agent(compare(b, r), { label: `compare ${i + 1}`, phase: 'Compare', schema: CMP, effort: 'high' }).then(c => ({ solve: r.questions, compare: c && c.questions }))
  })
const lost = blind.filter((_, i) => !out[i] || !out[i].compare)
if (lost.length) log('incomplete batches: ' + JSON.stringify(lost))
return { batches: out, lost }