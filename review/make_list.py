#!/usr/bin/env python3
"""Build private/review/index.html, the review checklist, from meta.yaml, classes.yaml and the audit reports.

Run from any folder. Ticks and remarks live in the browser under the question ID, so a rebuild keeps them.
"""
import glob, hashlib, html, json, re, sys
from datetime import date
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from common import read_yaml, units  # noqa: E402

HERE = Path(__file__).resolve().parent
BOILER = re.compile(r'^(Official( answer)? comparison( is)? pending\.|Solution pending\.|Independent solutions and mathematical verification are pending\.)$')
conf = read_yaml(HERE / 'classes.yaml')
CLS = {(r['id'], r['issue_sha']): r['class'] for r in conf['notes']}
EXTRA = {}
for r in conf['extra']:
    EXTRA.setdefault(r['id'], []).append((r['class'], r['note']))
IDRE = re.compile(r'IB/\d{4}/P\d/q[0-9A-Za-z.]+|I[AB]*/[a-z-]+/sheet-\d+/q[a-z0-9]+')
blind, told = set(), {}
for d in sorted((ROOT / 'private/audits').iterdir()):
    if not (d / 'report.yaml').is_file():
        continue  # packets that nobody has audited yet
    if (d / 'sample.yaml').is_file():
        blind |= {x.rstrip('.') for x in IDRE.findall((d / 'sample.yaml').read_text())}
    if d.name.startswith('codex-hard'):
        for r in read_yaml(d / 'report.yaml')['statement_problems']:
            told[r['id']] = r['note']
RANK = 'NABDC'
rows, pending, new = [], 0, 0
for folder, m in units():
    if m['solution']['status'] == 'missing':
        pending += 1
        continue
    i = m['id']
    notes = []
    for o in m['solution']['open_issues'] or []:
        o = re.sub(r'\s+', ' ', str(o)).strip()
        if BOILER.match(o):
            continue
        c = CLS.get((i, hashlib.sha256(o.encode()).hexdigest()[:12]))
        if c is None:
            new += 1
            c = 'B'
        notes.append((c, o))
    if not notes and i in told:
        notes.append(('C', re.sub(r'\s+', ' ', told[i]).strip()))
    notes += EXTRA.get(i, [])
    notes.sort(key=lambda x: RANK.index(x[0]))
    diff = m['difficulty'] or 0
    sec = m['section'] or ''
    b = i in blind
    if notes:
        g = notes[0][0]
    elif not b and diff >= 4:
        g = 'H'
    elif not b and (sec == 'II' or diff == 3):
        g = 'M'
    elif not b:
        g = 'L'
    else:
        g = 'Z'
    page = ROOT / 'site/private/questions' / i / 'index.html'
    src = m['source']
    pdf = src.get('archive') or ''
    rows.append(dict(i=i, g=g, c=m['course'], s=sec, d=diff, b=int(b), n=[list(x) for x in notes],
                     h=int(page.is_file()), p=f"{pdf}#page={src.get('page') or 1}" if pdf.endswith('.pdf') else '', f=m['solution']['status']))
order = 'NABDCHMLZ'
rows.sort(key=lambda r: (order.index(r['g']), -r['d'], r['s'] != 'II', r['c'], r['i']))
page = (HERE / 'template.html').read_text()
data = json.dumps(rows, ensure_ascii=False, separators=(',', ':')).replace('</', '<\\/')
(HERE / 'index.html').write_text(page.replace('__DATA__', data).replace('__DATE__', date.today().isoformat()).replace('__PENDING__', str(pending)))
count = {k: sum(r['g'] == k for r in rows) for k in order}
print(len(rows), 'answered;', pending, 'unanswered;', len(blind & {r['i'] for r in rows}), 'blind-audited;', new, 'new notes;', count, '; without page', sum(not r['h'] for r in rows), '; without PDF link', sum(not r['p'] for r in rows))
