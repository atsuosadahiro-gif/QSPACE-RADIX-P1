if not __debug__: raise RuntimeError("Run without -O")
from verify113 import *
def get(l):
 S=[{a for a,x in zip(A,r[3:21])if int(x)}for r in read(115,'weights')if r[:2]==['V15',l]]
 D=[[j for j,s in enumerate(S)if p<=s]for p in P]
 assert all(D)
 return S,D
def tuples116(s,ids):
 keys=sorted(s)
 def idx(p):return tuple(k for k,a in enumerate(keys) if a in p)
 pos=list(map(idx,[P[i] for i in ids]))
 assert all(P[i]<=s for i in ids)
 U={f&frozenset(s) for f in F}
 neg=[idx(x)for x in U if not any(x<y for y in U)]
 def rec(lo,hi,t):
  while True:
   mod=False
   for r in pos:
    d=sum(hi[k]for k in r)-t
    if d<0:return
    for k in r:
     if lo[k]<hi[k]-d:lo[k]=hi[k]-d;mod=True
   for r in neg:
    d=t-1-sum(lo[k]for k in r)
    if d<0:return
    for k in r:
     if hi[k]>lo[k]+d:hi[k]=lo[k]+d;mod=True
   if not mod:break
  if lo==hi:
   yield tuple(lo)+(t,)
   return
  k=min((i for i,x in enumerate(lo)if x<hi[i]),key=lambda i:hi[i]-lo[i])
  for x in range(lo[k],hi[k]+1):
   a,b=lo.copy(),hi.copy()
   a[k]=b[k]=x
   yield from rec(a,b,t)
 for t in range(1,21):
  yield from rec([1]*len(s),[15]*len(s),t)
def prune(l):
 S,D=get(l)
 while True:
  change=False
  for j,s in enumerate(S):
   forced=[i for i,d in enumerate(D)if d==[j]]
   for i,d in enumerate(D):
    if len(d)>1 and j in d and next(tuples116(s,forced+[i]),None)==None:
     d.remove(j);change=True
  if not change:break
 return S,D
# Capture exact, extendible tuples. A candidate has to reject every
# maximal failure and accept every success assigned solely to its rule.
def emit116(name,rows):
 f=io.StringIO()
 csv.writer(f,lineterminator='\n').writerows(rows)
 p=Path('QSPACE-RADIX-01-S116-'+name+'.csv')
 if '--make' in sys.argv:p.write_text(f.getvalue())
 assert p.read_text()==f.getvalue()
ranges=[['layout','rule','window','value','min','max','fixed','attainable']]
vectors=[['layout','rule','local_id']+[f'L{i}={x}' for i,x in A]+['threshold','max_fail','hits_40','extensions','atoms']]
thresholds=[['layout','t1','t2','t3','t4','t5','t6','count']]
full=(1<<len(P))-1
V={};fixed={};counts={}
for l in 'AB':
 S,D=prune(l)
 assert len(S)==6 and sum(map(len,S))==63
 assert [i for i,d in enumerate(D)if len(d)>1]==([40,44,70] if l=='A' else [40,44])
 R=[];covers=[];fixed[l]={}
 for j,s in enumerate(S):
  required=[i for i,d in enumerate(D)if d==[j]]
  rows=[];masks=[]
  for x in tuples116(s,required):
   vals=dict(zip(sorted(s),x))
   w=tuple(vals.get(a,0)for a in A)+(x[-1],)
   assert all(score(w,f)<w[-1]for f in F)
   mask=sum(1<<i for i,p in enumerate(P)if score(w,p)>=w[-1])
   assert all(mask>>i&1 for i in required)
   rows.append(w);masks.append(mask)
  assert len(rows)==len(set(rows))
  assert len({w[:-1]for w in rows})==len(rows)
  for h,i in enumerate([6,26,30,63,73]):assert all(bool(m>>i&1)==(j==h)for m in masks)
  R.append(rows);covers.append(masks)
 V[l]=R
 sizes=list(map(len,R))
 assert sizes==[40,8,2,42 if l=='A' else 1,3,4]
 ext=[[0]*n for n in sizes];hist=co.Counter()
 for choice in it.product(*(range(n)for n in sizes)):
  union=0
  for j,k in enumerate(choice):union|=covers[j][k]
  assert full^union in (0,1<<40)
  if union!=full:continue
  for j,k in enumerate(choice):ext[j][k]+=1
  hist[tuple(R[j][k][-1]for j,k in enumerate(choice))]+=1
 counts[l]=sum(hist.values())
 for ts,n in sorted(hist.items()):thresholds.append([l,*ts,n])
 print(l,counts[l],len(hist),hist.get((19,20,20,20,20,20)))
 assert all(n>0 for line in ext for n in line)
 assert [sum(m>>40&1 for m in ms)for ms in covers]==[16,0,0,40 if l=='A' else 1,0,0]
 for j,rows in enumerate(R):
  for k,w in enumerate(rows):
   m=covers[j][k]
   vectors.append([l,j+1,k+1,*w,max(score(w,f)for f in F),m>>40&1,ext[j][k],' '.join(str(i)for i in range(75)if m>>i&1)])
  for a,col in zip(A+[('t','')],zip(*rows)):
   if not max(col):continue
   vals=sorted(set(col))
   assert vals==list(range(min(vals),max(vals)+1))
   if len(vals)==1 and a[0]!='t':fixed[l][j,a]=vals[0]
   ranges.append([l,j+1,*a,min(vals),max(vals),int(len(vals)==1),' '.join(map(str,vals))])
  print(j+1,len(rows),sum(len(set(c))==1 and max(c)>0 for c in list(zip(*rows))[:-1]),sorted({w[-1]for w in rows}))
 # Cross-check the seed in S115, including every recorded decision.
 seed=[tuple(map(int,r[3:22])) for r in read(115,'weights')if r[:2]==['V15',l]]
 assert all(w in R[j]for j,w in enumerate(seed))
 for i,obs,status,*_ in data:
  partobs=part(W[int(i)],obs)
  assert any(score(w,partobs)>=w[-1] for w in seed)==(status=='pass')
assert counts=={'A':313344,'B':7680}
assert [len(fixed[l])for l in 'AB']==[38,49]
assert len(fixed['A'].items()&fixed['B'].items())==37
def change(w,a,x):
 v=list(w);v[A.index(a)]=x
 return tuple(v)
for j in (1,2,4,5):assert V['A'][j]==V['B'][j]
assert {change(w,(1,46),1)for w in V['B'][0]}==set(V['A'][0])
w=V['B'][3][0]
assert w[A.index((8,-18))]==1
v=change(w,(8,-18),0)
assert v in V['A'][3] and score(v,P[40])>=v[-1]
emit116('ranges',ranges)
emit116('vectors',vectors)
emit116('thresholds',thresholds)
print('PASS S116')
