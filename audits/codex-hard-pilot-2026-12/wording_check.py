# Read-only: alphabetic words of each Tripos question.tex against the text layer of its original pages.
import sys,re,subprocess,difflib,json,collections
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'scripts')  # run from the project root
from common import units
lig={'ﬁ':'fi','ﬂ':'fl','ﬀ':'ff','ﬃ':'ffi','ﬄ':'ffl','’':"'",'‘':"'"}
U=[(p,m) for p,m in units() if m['type']=='tripos' and (p/'question.tex').exists()]
def pages(m): return tuple(m['source'].get('pages') or [m['source'].get('page')])
keys={(m['source']['archive'],g) for p,m in U for g in pages(m) if m['source'].get('archive') and g}
def text(k):
    r=subprocess.run(['gs','-q','-dNOPAUSE','-dBATCH','-sDEVICE=txtwrite',f'-dFirstPage={k[1]}',f'-dLastPage={k[1]}','-sOutputFile=-',k[0]],capture_output=True)
    return k,r.stdout.decode('utf8','replace')
with ThreadPoolExecutor(6) as ex: P=dict(ex.map(text,sorted(keys)))
def words(t):
    for a,b in lig.items(): t=t.replace(a,b)
    return re.findall(r"[a-z]{3,}",re.sub(r'(\w)-\s*\n\s*(\w)',r'\1\2',t).lower())
def tex(t):
    t=re.sub(r'\\\[.*?\\\]|\$[^$]*\$|\\\(.*?\\\)',' ',t,flags=re.S); t=re.sub(r'\\(begin|end)\{[^}]*\}(\[[^\]]*\])?|\\diagram\{[^}]*\}\{[^}]*\}|\\[a-zA-Z]+',' ',t); return words(t)
import random
from multiprocessing import Pool
STOP=set('sin cos tan exp log det sup inf lim max min mod ker dim adj var tanh cosh sinh cot sec'.split())
def full(t):   # keep words inside maths \text{}, drop other maths and commands
    t=re.sub(r'\\(begin|end)\{[^}]*\}(\[[^\]]*\])?|\\diagram\{[^}]*\}\{[^}]*\}',' ',t)
    def m(x): return ' '+' '.join(re.findall(r'\\(?:text|textrm|mathrm|mbox|textit|emph|mathit)\{([^{}]*)\}',x.group(0)))+' '
    t=re.sub(r'\\\[.*?\\\]|\$[^$]*\$|\\\(.*?\\\)',m,t,flags=re.S)
    return words(re.sub(r'\\[a-zA-Z]+',' ',t))
def flags(a,b,vocab):
    ops=difflib.SequenceMatcher(None,a,b,autojunk=False).get_opcodes(); r=[]
    for t,i1,i2,j1,j2 in ops[1:-1]:
        if t=='insert' and j2-j1<=3 and i1>1:
            w=[x for x in b[j1:j2] if vocab[x]>=3 and x not in STOP]
            if w: r.append((' '.join(a[max(0,i1-3):i1]),' '.join(w),' '.join(a[i1:i1+3])))
    return r
A={m['id']:full((p/'question.tex').read_text()) for p,m in U}
B={m['id']:words(' '.join(P.get((m['source'].get('archive'),g),'') for g in pages(m))) for p,m in U}
vocab=collections.Counter(x for a in A.values() for x in set(a))
rng=random.Random(20261224); ctl=[]
for i in rng.sample(sorted(A),400):
    c=[k for k in range(4,len(A[i])-4) if vocab[A[i][k]]>=3]
    if c: ctl.append((i,rng.choice(c)))
def one(i): return i,flags(A[i],B[i],vocab)
def con(x):
    i,k=x; a=A[i][:k]+A[i][k+1:]; w=A[i][k]; base=len([1 for f in flags(A[i],B[i],vocab) if w in f[1].split()])
    return len([1 for f in flags(a,B[i],vocab) if w in f[1].split()])>base
if __name__=='__main__':
    import multiprocessing as mp
    with mp.get_context('fork').Pool(6) as pool:
        R=[r for r in pool.map(one,sorted(A),20) if r[1]]; C=pool.map(con,ctl,10)
    print('control: found',sum(C),'of',len(C)); print('questions',len(A),'flagged',len(R))
    for i,f in R: print(i,f[:4])
