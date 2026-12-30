if not __debug__: raise RuntimeError("Do not use -O")
from verify113 import *
import subprocess,tempfile
def mask(p):return sum(1<<i for i,a in enumerate(A)if a in p)
U=list(map(mask,P))
N=list(map(mask,F))
B=sorted(b for b in set(N)if not any(b!=c and b&c==b for c in N))
adj=[0]*75
for i,j in it.combinations(range(75),2):
 a,b=U[i]|U[j],U[i]&U[j]
 if any(a&~(x|y)==0 and b&~(x&y)==0 for x in N if b&~x==0 for y in N):
  adj[i]|=1<<j
  adj[j]|=1<<i
anc=[6,26,30,63,73]
assert all(adj[i]>>j&1 for i,j in it.combinations(anc,2))
order=sorted(range(75),key=lambda i:-adj[i].bit_count())
def walk(s,d,v,used,cost):
 global calls
 calls+=1
 if cost>limit:return
 if not v:
  owners.add(tuple(next(j+1 for j,m in enumerate(s) if m>>k&1)for k in [19,69]))
  patterns[tuple(used)]+=1
  return
 levels=[v]+[0]*6
 for q in d:
  for k in range(6,0,-1):levels[k]|=levels[k-1]&q
 if v!=levels[1]:return
 r=next(v^x for x in levels[2:]+[0]if x!=v)
 i=next(i for i in order if r>>i&1)
 for j,x in enumerate(d):
  if x>>i&1:
   t=s[j]|1<<i
   free=x&~adj[i]
   for h in H[i]:
    rem=h&~t
    if rem&(rem-1)==0:free&=~rem
   walk(s[:j]+[t]+s[j+1:],d[:j]+[free]+d[j+1:],v^(1<<i),used[:j]+[used[j]|U[i]]+used[j+1:],cost+(U[i]&~used[j]).bit_count())
v=(1<<75)-1-sum(1<<i for i in anc)
assert len(A)==18 and set(A)<=set().union(*F)
assert all(not lab[p-{a}] for p in P for a in p)
assert len(B)==66 and sum(m.bit_count() for m in adj)==2*863
for mode in ['common','variable']:
 assert sum(int(x)>0 for row in read(114,'weights')if row[0]==mode for x in row[2:20])==67
labels={}
table=read(115,'weights')
assert len(table)==36
for case,names in [('C16','AB'),('V15','AB'),('C15','C'),('V14','C')]:
 for name in names:
  Wt=[]; assigned=[]; support=[]
  for c,l,j,*w,mx,z,ids in table:
   if (c,l)!=(case,name):continue
   w=list(map(int,w))
   assert len(w)==19 and int(j)==len(Wt)+1
   assert min(w)>=0 and max(w[:-1])<=int(case[1:])
   assert 1<=w[-1]<=20 and (case[0]!='C'or w[-1]==20)
   assert max(score(w,f)for f in F)==int(mx)<w[-1]
   g=list(map(int,ids.split()))
   assert all(score(w,P[i])>=w[-1] for i in g)
   m=sum(1<<i for i,x in enumerate(w[:-1])if x)
   assert m.bit_count()==int(z) and mask(set().union(*(P[i]for i in g)))==m
   support.append(m);assigned.append(g);Wt.append(w)
  assert len(Wt)==6 and sorted(sum(assigned,[]))==list(range(75))
  assert all(a in g for a,g in zip(anc,assigned))
  assert labels.setdefault(name,tuple(support))==tuple(support)
  assert sum(m.bit_count()for m in support)==63+(name=='C')
  for i,j,z,*_ in data:
   p=part(W[int(i)],j)
   assert any(score(w,p)>=w[-1]for w in Wt)==(z=='pass')
  print(case,name,len(data),'PASS')
def cells(name):
 return {(j+1,a)for j,m in enumerate(labels[name])for k,a in enumerate(A)if m>>k&1}
core=cells('A')&cells('B')&cells('C')
assert len(core)==62
assert cells('A')-core=={(1,(1,46))}
assert cells('B')-core=={(4,(8,-18))}
assert cells('C')-cells('A')=={(4,(6,2))}
with tempfile.TemporaryDirectory()as tmp:
 exe=tmp+'/check'
 subprocess.run(['g++','-O3','-std=c++17','check114.cpp','-o',exe],check=True)
 for case,limit,names in [('V19',63,'AB'),('C15',64,'C'),('V14',64,'C')]:
  H=[[]for _ in P];groups=[];ng=0
  for mode,ids in read(115,'groups'):
   if mode!=case:continue
   g=list(map(int,ids.split()))
   assert g==sorted(set(g)) and 3<=len(g)<=75 and g[0]>=0 and g[-1]<75
   m=sum(1<<i for i in g)
   for i in g:H[i].append(m)
   groups.extend([len(g),*g]);ng+=1
  args=[20,int(case[1:]),19 if case[0]=='V' else 0,len(B),ng,*U,*B,*groups]
  out=subprocess.run([exe],input=' '.join(map(str,args)),text=True,capture_output=True,check=True)
  calls=0
  patterns=co.Counter()
  owners=set()
  u=[U[i]for i in anc]+[0]
  walk([1<<i for i in anc]+[0],[v&~adj[i]for i in anc]+[v],v,u,sum(i.bit_count()for i in u))
  print(case,out.stdout.strip(),calls,'nodes',len(patterns),'layouts')
  assert set(patterns)=={labels[a]for a in names}
  assert owners==({(1,1),(1,4)} if case=='V19' else {(4,1)})
assert [k for k,p in enumerate(P) if not any(all((j,a)in core for a in p)for j in range(1,7))]==[69]
print('PASS S115')
