if not __debug__:raise RuntimeError('Run without -O')
import csv,itertools as it,collections as co,math,io,sys,json
from pathlib import Path
rows=list(csv.reader(open('QSPACE-RADIX-01-S116-vectors.csv')))[1:]
def data(l,j):
 d={int(r[2]):list(map(int,r[3:22]))for r in rows if r[:2]==[l,str(j)]}
 assert list(d)==list(range(1,len(d)+1))
 return list(d.values())
R=[data('A',j)for j in range(1,7)]
assert list(map(len,R))==[40,8,2,42,3,4]
for j in [2,3,5,6]:assert R[j-1]==data('B',j)
for x,y in zip(R[0],data('B',1),strict=True):
 assert x[2]==1 and y==x[:2]+[0]+x[3:]
assert data('B',4)==[R[3][26][:16]+[1]+R[3][26][17:]] and R[3][26][16]==0
for r in rows:
 l,j,i=r[0],int(r[1]),int(r[2])
 assert int(r[23])==int((j==1 and i>=25)or(j==4 and i not in [29,30]))
for d in R:assert len({tuple(x[:-1])for x in d})==len(d)
def components(g):
 seen=set()
 for i in g:
  if i in seen:continue
  q=[i];seen.add(i)
  for x in q:
   for y in sorted(g[x]-seen):q.append(y);seen.add(y)
  yield sorted(q)
def graph(d,k,fix):
 g={i:set()for i in range(1,len(d)+1)}
 for i,j in it.combinations(g,2):
  a,b=d[i-1],d[j-1]
  delta=[abs(x-y)for x,y in zip(a[:-1],b[:-1])]
  if sum(delta)<=k and max(delta)<=1 and abs(a[-1]-b[-1])<=int(not fix):
   g[i].add(j);g[j].add(i)
 return g
def emit(tag,rows):
 f=io.StringIO();csv.writer(f,lineterminator='\n').writerows(rows)
 p=Path('QSPACE-RADIX-01-S117-'+tag+'.csv')
 if '--make'in sys.argv:p.write_text(f.getvalue())
 assert p.read_text()==f.getvalue()
def build():
 summary=[['mode','components','min','max','total','factor_counts_1_to_6']]
 detail=[['mode','component','size','A','B']+['rule'+str(i)for i in range(1,7)]]
 links=[['mode','rule','from','to','weight_edits','threshold_delta']]
 for mode,k,fix,swap in [('fixed',1,True,False),('joint',1,False,False),('transfer',1,False,True),('K2',2,False,True),('K3',3,False,True),('K4',4,False,True)]:
  gs=[graph(d,k,fix) for d in R]
  assert len(list(components(gs[0])))==1 and len(list(components({i:s&set(range(25,41))for i,s in gs[0].items()if i>=25})))==1
  for j,g in enumerate(gs):
   for a in g:
    for b in sorted(g[a]):
     if a<b:
      x,y=R[j][a-1],R[j][b-1]
      links.append([mode,j+1,a,b,sum(abs(r-s)for r,s in zip(x[:-1],y[:-1])),y[-1]-x[-1]])
  # Virtual fourth-rule ID 43 denotes B. Swap also moves one unit in rule 1.
  gs[3][43]=set()
  if swap:
   gs[3][43].add(27);gs[3][27].add(43)
   links.append([mode,'1+4',27,43,2,0])
  if k==3:
   assert all(all(w[i] in [5,4] for i in range(4)) and w[:4]==[5,5,4,4] or all(r>s for r,s in zip(w,[5,5,4,4]))for w in R[3])
   assert gs[5][1]==set()
  if k==4:
   assert 8 in gs[3][3] and 3 in gs[5][1]
  parts=[list(components(g))for g in gs]
  sizes=[]
  for idx,p in enumerate(it.product(*parts),1):
   scale=math.prod(len(p[i])for i in [1,2,4,5])
   a=sum(16 if i in (29,30)else 40 for i in p[3]if i!=43)*scale
   b=40*(43 in p[3])*scale
   sizes.append(a+b)
   detail.append([mode,idx,a+b,a,b,*[' '.join(map(str,x))for x in p]])
  assert sum(sizes)==321024
  summary.append([mode,len(sizes),min(sizes),max(sizes),sum(sizes),' '.join(str(len(p))for p in parts)])
  print(summary[-1])
 assert [x[1] for x in summary[1:]]==[92,46,44,12,4,1]
 emit('summary',summary);emit('components',detail);emit('edges',links)
if __name__=='__main__':build()

# Cross-check by comparing every pair of admissible (rule 1, rule 4)
# states directly, allowing simultaneous edits across both rules.
def direct():
 states=[]
 for l in 'AB':
  for i,x in enumerate(data(l,1),1):
   for j,y in enumerate(data(l,4),1):
    if j in [29,30] and i<25:continue
    w=x[:-1]+y[:-1]
    unary=sum(((1<<n)-1)<<(16*k) for k,n in enumerate(w))
    odd=sum((n%2)<<k for k,n in enumerate(w))
    states.append((l,i,j if l=='A' else 43,y[-1],unary,odd))
 assert len(states)==1672
 modes=['fixed','joint','transfer','K2','K3','K4']
 graphs=[{i:set()for i in range(len(states))}for m in modes]
 for a,b in it.combinations(range(len(states)),2):
  l,i,j,t,w,o=states[a];q,h,k,u,z,p=states[b]
  d=(w^z).bit_count()
  if d>4 or d!=(o^p).bit_count() or abs(t-u)>1:continue
  start=(int(t!=u) if d==1 else 2 if l!=q and d==2 else d+1)
  for g in graphs[start:]:g[a].add(b);g[b].add(a)
 for mode,g in zip(modes,graphs):
  actual={frozenset(c)for c in components(g)}
  expected=set()
  for r in list(csv.reader(open('QSPACE-RADIX-01-S117-components.csv')))[1:]:
   if r[0]==mode:
    allowed=set(map(int,r[8].split()))
    expected.add(frozenset(i for i,x in enumerate(states)if x[2]in allowed))
  assert actual==expected
 print('PASS S117',math.comb(len(states),2))
if __name__=='__main__':direct()
