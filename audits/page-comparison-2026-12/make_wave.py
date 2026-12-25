import sys,yaml,re,random,json,collections
from pathlib import Path
sys.path.insert(0,'scripts')
from common import units
wave=sys.argv[1]; N=int(sys.argv[2]); S=Path('/private/tmp/claude-501/s/808217661037/scratchpad')
A=Path('private/audits/page-comparison-2026-12'); A.mkdir(parents=True,exist_ok=True); K=S/f'pq{wave}'; (K/'pages').mkdir(parents=True,exist_ok=True)
seen=set()
for d in ('codex-hard-pilot-2026-12','codex-hard-rest-2026-12','blind-wave-2026-12','statistics-transcription-2026-12'): seen|={r['id'] for r in yaml.safe_load(open(f'private/audits/{d}/sample.yaml'))['sample']}
for f in A.glob('wave*.json'):
    if f.stem!=f'wave{wave}': seen|=set(json.load(open(f)))
R=[]; skip=[]
for p,m in units():
    if m['id'] in seen or m['solution']['status']=='missing': continue
    s=m['source']; a=s.get('archive')
    if not a or not Path(a).is_file(): skip.append(m['id']); continue
    q=(p/'question.tex').read_text(); figs=sorted(set(re.findall(r'\\diagram\{([a-z0-9-]+)\}',q)))
    R.append(dict(id=m['id'],a=a,pages=s.get('pages') or [s['page']],q=q,figs=[str((p/'figures'/(f+'.png')).resolve()) for f in figs]))
print('left',len(R),'no archive',len(skip),skip[:12])
yr=lambda r:-int(r['id'].split('/')[1]) if r['id'].split('/')[1].isdigit() else 1
R.sort(key=lambda r:(yr(r),r['a'],r['pages'],r['id'])); R=R[:N]; assert all(isinstance(x,int) for r in R for x in r['pages'])
rng=random.Random(20261225+int(wave))
pl=[('\\leqslant','<'),('\\geqslant','>'),('_n','_m'),('_{n}','_{n+1}'),('\\tilde','\\hat'),('\\bar','\\hat'),('^2','^3'),('\\sin','\\cos'),('+','-'),('_1','_2'),("'",''),('\\partial','\\mathrm d'),('\\subseteq','\\supseteq'),('\\frac12','\\frac13'),('\\mathbf','\\hat'),('2\\pi','\\pi')]
C={}
for a,b in pl:
    H=[r for r in R if '$' in r['q'] and a in r['q'] and r['id'] not in C]
    if not H: print('none with',a); continue
    r=rng.choice(H); q=r['q']; pos=[x.start() for x in re.finditer(re.escape(a),q) if q[:x.start()].count('$')%2==1 or re.search(r'\\\[[^\]]*$',q[:x.start()])]
    if not pos: print('no maths place',a); continue
    i=rng.choice(pos); r['q2']=q[:i]+b+q[i+len(a):]; C[r['id']]=f'{a} -> {b}: '+r['q2'][max(0,i-40):i+40]
for r in R: (K/(r['id'].replace('/','_')+'.md')).write_text(f"# {r['id']}\narchive: {r['a']}\npages: {r['pages']}\n"+''.join(f'figure: {f}\n' for f in r['figs'])+f"\n```latex\n{r.get('q2',r['q']).strip()}\n```\n")
json.dump(C,open(S/f'pcontrols{wave}.json','w'),indent=1); L=[r['id'] for r in R]; json.dump(L,open(A/f'wave{wave}.json','w'),indent=0)
k=13; B=[L[i:i+k] for i in range(0,len(L),k)]; js=(S/'stat.js').read_text()
js=re.sub(r'const B = .*',lambda _:'const B = '+json.dumps(B),js,count=1).replace("/statq'",f"/pq{wave}'").replace("'statistics-transcription'",f"'page-comparison-{wave}'").replace('every remaining Statistics question','further questions')
a='Do not open the unit folders, solutions or audit files.'; assert js.count(a)==1
js=js.replace(a,'If a file lists figures, open each figure image too and compare its contents (all numbers, labels, arrows and shapes) with the page; a table or drawing replaced by such a figure is not a difference if they agree. Apart from these listed figures do not open the unit folders, solutions or audit files.')
(S/f'pages{wave}.js').write_text(js); print(len(L),len(B),L[0],L[-1],len(C)); print(json.dumps(C,indent=0)[:2600])
