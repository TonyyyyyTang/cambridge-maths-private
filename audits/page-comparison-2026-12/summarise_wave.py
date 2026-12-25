import json,sys
w,t=sys.argv[1:3]; S='/private/tmp/claude-501/s/808217661037/scratchpad/'; T='/private/tmp/claude-501/-Users-tony-Cambridge-All-in-one-Maths/469b0a63-55a6-49a0-82f4-27733422682c/tasks/'+t+'.output'
d=json.load(open(T)); r=d.get('result',d); r=json.loads(r) if isinstance(r,str) else r
ids=json.load(open(f'private/audits/page-comparison-2026-12/wave{w}.json')); sl={i.replace('/','_'):i for i in ids}
Q={sl.get(q['id'].replace('/','_'),q['id']):q for b in r['batches'] if b for q in b['questions']}
C=json.load(open(S+f'pcontrols{w}.json')); json.dump(Q,open(S+f'pres{w}.json','w'))
print(len(Q),'missing',set(ids)-set(Q),'extra',set(Q)-set(ids),'lost',len(r['lost']),'illegible',[i for i,q in Q.items() if not q['legible']])
for i in C: print('CONTROL',i,'FOUND' if not Q[i]['same'] else 'MISSED','|',Q[i]['differences'][:160])
X=[(i,q) for i,q in Q.items() if i not in C and (not q['same'] or q['differences'])]; print(len(X),'reported')
for i,q in sorted(X,key=lambda x:(x[1]['matters']!='yes',x[1]['same'])): print('-',q['matters'],'same' if q['same'] else 'DIFF',i,'|',q['differences'][:900])
